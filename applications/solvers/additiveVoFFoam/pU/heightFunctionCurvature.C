/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 Oak Ridge National Laboratory
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "heightFunctionCurvature.H"
#include "PstreamBuffers.H"
#include "HashTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::heightFunctionCurvature::updateCellBoxes()
{
    if (cellMin_.size() == mesh_.nCells() && !mesh_.dynamic())
    {
        return;
    }

    const pointField& points = mesh_.points();
    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();

    cellMin_.setSize(mesh_.nCells());
    cellSpan_.setSize(mesh_.nCells());

    forAll(cells, celli)
    {
        point lo(point::max), hi(point::min);

        const cell& c = cells[celli];
        forAll(c, i)
        {
            const face& f = faces[c[i]];
            forAll(f, j)
            {
                lo = min(lo, points[f[j]]);
                hi = max(hi, points[f[j]]);
            }
        }

        cellMin_[celli] = lo;
        cellSpan_[celli] = hi - lo;
    }

    bounds_ = boundBox(points, true);
}


namespace Foam
{
    //- First slot of a packed lattice index in a table of mask + 1 slots
    inline uint64_t firstSlot(const int64_t key, const uint64_t mask)
    {
        uint64_t h = uint64_t(key);
        h ^= h >> 33;
        h *= 0xff51afd7ed558ccdULL;
        h ^= h >> 33;
        return h & mask;
    }
}


inline int64_t Foam::heightFunctionCurvature::pack(const latticeIndex& k)
{
    const int64_t offset = int64_t(1) << 20;

    return
        ((int64_t(k[0]) + offset) << 42)
      | ((int64_t(k[1]) + offset) << 21)
      | (int64_t(k[2]) + offset);
}


void Foam::heightFunctionCurvature::resetTable(const label n)
{
    label size = 1024;
    while (size < 2*n)
    {
        size *= 2;
    }

    if (slotKey_.size() != size)
    {
        slotKey_.setSize(size);
        slotValue_.setSize(size);
    }
    slotKey_ = int64_t(-1);

    keys_.clear();
    f_.clear();
    uniform_.clear();
}


inline Foam::label Foam::heightFunctionCurvature::findPacked
(
    const int64_t key
) const
{
    const uint64_t mask = slotKey_.size() - 1;

    for (uint64_t slot = firstSlot(key, mask); ; slot = (slot + 1) & mask)
    {
        if (slotKey_[slot] == key)
        {
            return slotValue_[slot];
        }
        if (slotKey_[slot] == -1)
        {
            return -1;
        }
    }
}


Foam::label Foam::heightFunctionCurvature::insert
(
    const latticeIndex& k,
    const scalar f,
    const bool uniform
)
{
    // Keep the table at most half full
    if (2*(keys_.size() + 1) > slotKey_.size())
    {
        const List<latticeIndex> keys(keys_);
        slotKey_.setSize(2*slotKey_.size());
        slotValue_.setSize(slotKey_.size());
        slotKey_ = int64_t(-1);

        const uint64_t mask = slotKey_.size() - 1;
        forAll(keys, i)
        {
            const int64_t key = pack(keys[i]);
            uint64_t slot = firstSlot(key, mask);
            while (slotKey_[slot] != -1)
            {
                slot = (slot + 1) & mask;
            }
            slotKey_[slot] = key;
            slotValue_[slot] = i;
        }
    }

    const int64_t key = pack(k);
    const uint64_t mask = slotKey_.size() - 1;

    uint64_t slot = firstSlot(key, mask);
    while (slotKey_[slot] != -1)
    {
        if (slotKey_[slot] == key)
        {
            return slotValue_[slot];
        }
        slot = (slot + 1) & mask;
    }

    slotKey_[slot] = key;
    slotValue_[slot] = keys_.size();
    keys_.append(k);
    f_.append(f);
    uniform_.append(uniform);

    return keys_.size() - 1;
}


Foam::label Foam::heightFunctionCurvature::find(latticeIndex k) const
{
    const Vector<label>& D = mesh_.solutionD();

    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] < 0)
        {
            k[d] = 0;
        }
        else if (k[d] < wallLow_[d] && mirrorLow_[d])
        {
            k[d] = 2*wallLow_[d] - 1 - k[d];
        }
        else if (k[d] >= wallHigh_[d] && mirrorHigh_[d])
        {
            k[d] = 2*wallHigh_[d] - 1 - k[d];
        }
    }

    return findPacked(pack(k));
}


Foam::point Foam::heightFunctionCurvature::center(const latticeIndex& k) const
{
    return point
    (
        origin_.x() + (k[0] + 0.5)*delta_.x(),
        origin_.y() + (k[1] + 0.5)*delta_.y(),
        origin_.z() + (k[2] + 0.5)*delta_.z()
    );
}


bool Foam::heightFunctionCurvature::column
(
    const latticeIndex& k,
    const label axis,
    scalar& s,
    label& orientation
) const
{
    const label i0 = find(k);

    if (i0 < 0 || !uniform_[i0])
    {
        return false;
    }

    // A column depends on its stored cell and axis only: a mirrored index
    // differs from its image in a transverse direction
    const label memo = 3*i0 + axis;

    if (columnState_[memo] == 0)
    {
        const bool valid = evaluateColumn(i0, k, axis, s, orientation);

        columnState_[memo] = valid ? 2 : 1;
        if (valid)
        {
            columnS_[memo] = s;
            columnOrientation_[memo] = orientation;
        }
        return valid;
    }

    if (columnState_[memo] == 1)
    {
        return false;
    }

    s = columnS_[memo];
    orientation = columnOrientation_[memo];
    return true;
}


bool Foam::heightFunctionCurvature::evaluateColumn
(
    const label i0,
    const latticeIndex& k,
    const label axis,
    scalar& s,
    label& orientation
) const
{
    // Values along the column; cells that are not stored continue the phase
    // of the last stored cell
    const label n = 2*nHalf_ + 1;
    scalar v[2*nHalf_ + 1];
    v[nHalf_] = f_[i0];

    for (label dir = -1; dir <= 1; dir += 2)
    {
        scalar last = f_[i0];
        latticeIndex kk(k);

        for (label m = 1; m <= nHalf_; ++m)
        {
            kk[axis] = k[axis] + dir*m;
            const label i = find(kk);

            if (i >= 0)
            {
                if (!uniform_[i])
                {
                    return false;
                }
                last = f_[i];
            }
            else
            {
                last = last > 0.5 ? 1 : 0;
            }

            v[nHalf_ + dir*m] = last;
        }
    }

    // Transitions: runs of mixed cells and of pure neighbors of opposite
    // phase, each bounded by its pure end cells. The column takes the one
    // nearest to its center; other interfaces along the column do not
    // affect it.
    auto mixed = [](const scalar f)
    {
        return f > 0 && f < 1;
    };
    auto involved = [&](const label j)
    {
        return
            mixed(v[j])
         || (j > 0 && (v[j] > 0.5) != (v[j - 1] > 0.5))
         || (j < n - 1 && (v[j] > 0.5) != (v[j + 1] > 0.5));
    };

    label lo = -1, hi = -1, distance = labelMax;
    for (label j = 0; j < n; )
    {
        if (!involved(j))
        {
            ++j;
            continue;
        }

        label first = j, last = j;
        while
        (
            last + 1 < n
         && involved(last + 1)
         && (mixed(v[last]) || mixed(v[last + 1])
          || (v[last] > 0.5) != (v[last + 1] > 0.5))
        )
        {
            ++last;
        }
        j = last + 1;

        const label l = mixed(v[first]) ? first - 1 : first;
        const label h = mixed(v[last]) ? last + 1 : last;
        const label d =
            nHalf_ < l ? l - nHalf_ : (nHalf_ > h ? nHalf_ - h : 0);

        if (d < distance)
        {
            distance = d;
            lo = l;
            hi = h;
        }
    }

    if (lo < 0 || hi >= n || v[lo] == v[hi])
    {
        return false;
    }

    // One interface: monotonic from one end to the other
    scalar sum = 0;
    for (label j = lo; j <= hi; ++j)
    {
        sum += v[j];

        if (j < hi && (v[lo] > 0.5 ? v[j + 1] > v[j] : v[j + 1] < v[j]))
        {
            return false;
        }
    }

    const scalar d = delta_[axis];

    if (v[lo] > 0.5)
    {
        orientation = 1;
        s = (lo - nHalf_ - 0.5 + sum)*d;
    }
    else
    {
        orientation = -1;
        s = (hi - nHalf_ + 0.5 - sum)*d;
    }

    return true;
}


bool Foam::heightFunctionCurvature::heightCurvature
(
    const latticeIndex& k,
    const vector& n,
    scalar& kappa
) const
{
    const Vector<label>& D = mesh_.solutionD();

    // Solution axes in decreasing order of the normal component
    label axes[3];
    label nAxes = 0;
    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] > 0)
        {
            axes[nAxes++] = d;
        }
    }
    for (label i = 1; i < nAxes; ++i)
    {
        for (label j = i; j > 0 && mag(n[axes[j]]) > mag(n[axes[j - 1]]); --j)
        {
            Swap(axes[j], axes[j - 1]);
        }
    }

    scalar dMin = vGreat;
    for (label i = 0; i < nAxes; ++i)
    {
        dMin = min(dMin, delta_[axes[i]]);
    }

    for (label ai = 0; ai < nAxes; ++ai)
    {
        const label axis = axes[ai];

        label t[2] = {0, 0};
        label nt = 0;
        for (label i = 0; i < nAxes; ++i)
        {
            if (axes[i] != axis)
            {
                t[nt++] = axes[i];
            }
        }

        const label nj = nt == 2 ? 1 : 0;

        scalar h[3][3];
        label orientation0 = 0;
        bool valid = true;

        for (label i = -1; i <= 1 && valid; ++i)
        {
            for (label j = -nj; j <= nj && valid; ++j)
            {
                latticeIndex kk(k);
                kk[t[0]] += i;
                if (nj)
                {
                    kk[t[1]] += j;
                }

                scalar s = 0;
                label orientation = 0;
                valid =
                    column(kk, axis, s, orientation)
                 && (orientation0 == 0 || orientation == orientation0);

                orientation0 = orientation;
                h[i + 1][j + 1] = s;
            }
        }

        if (!valid)
        {
            continue;
        }

        const scalar d1 = delta_[t[0]];
        const scalar hx = (h[2][1] - h[0][1])/(2*d1);
        const scalar hxx = (h[2][1] - 2*h[1][1] + h[0][1])/sqr(d1);

        if (nj)
        {
            const scalar d2 = delta_[t[1]];
            const scalar hy = (h[1][2] - h[1][0])/(2*d2);
            const scalar hyy = (h[1][2] - 2*h[1][1] + h[1][0])/sqr(d2);
            const scalar hxy =
                (h[2][2] - h[2][0] - h[0][2] + h[0][0])/(4*d1*d2);

            kappa =
              - orientation0
               *(hxx*(1 + sqr(hy)) + hyy*(1 + sqr(hx)) - 2*hxy*hx*hy)
               /pow(1 + sqr(hx) + sqr(hy), 1.5);
        }
        else
        {
            kappa = -orientation0*hxx/pow(1 + sqr(hx), 1.5);
        }

        kappa = sign(kappa)*min(mag(kappa), 1/dMin);

        return true;
    }

    return false;
}


void Foam::heightFunctionCurvature::exchange
(
    const UList<latticeIndex>& keys,
    const UList<FixedList<scalar, 2>>& values,
    const List<boundBox>& boxes,
    List<latticeIndex>& recvKeys,
    List<FixedList<scalar, 2>>& recvValues
) const
{
    recvKeys.clear();
    recvValues.clear();

    if (!Pstream::parRun())
    {
        return;
    }

    // Box of the entries, to skip the processors out of reach
    boundBox mine(boundBox::invertedBox);
    forAll(keys, i)
    {
        const point c(center(keys[i]));
        mine.min() = min(mine.min(), c);
        mine.max() = max(mine.max(), c);
    }

    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    for (label proci = 0; proci < Pstream::nProcs(); ++proci)
    {
        const boundBox& box = boxes[proci];

        if
        (
            proci == Pstream::myProcNo()
         || !keys.size()
         || box.min().x() > box.max().x()
         || !box.overlaps(mine)
        )
        {
            continue;
        }

        DynamicList<latticeIndex> sendKeys;
        DynamicList<FixedList<scalar, 2>> sendValues;

        forAll(keys, i)
        {
            if (box.contains(center(keys[i])))
            {
                sendKeys.append(keys[i]);
                sendValues.append(values[i]);
            }
        }

        if (sendKeys.size())
        {
            UOPstream os(proci, pBufs);
            os << sendKeys << sendValues;
        }
    }

    labelList recvSizes;
    pBufs.finishedSends(recvSizes);

    DynamicList<latticeIndex> allKeys;
    DynamicList<FixedList<scalar, 2>> allValues;

    for (label proci = 0; proci < Pstream::nProcs(); ++proci)
    {
        if (proci == Pstream::myProcNo() || recvSizes[proci] == 0)
        {
            continue;
        }

        UIPstream is(proci, pBufs);
        const List<latticeIndex> k(is);
        const List<FixedList<scalar, 2>> v(is);

        allKeys.append(k);
        allValues.append(v);
    }

    recvKeys.transfer(allKeys);
    recvValues.transfer(allValues);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::heightFunctionCurvature::heightFunctionCurvature
(
    const fvMesh& mesh
)
:
    mesh_(mesh),
    origin_(Zero),
    delta_(Zero),
    wallLow_(Zero),
    wallHigh_(Zero),
    mirrorLow_(false),
    mirrorHigh_(false)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::heightFunctionCurvature::curvature
(
    const volScalarField& alpha,
    const volVectorField& nHat,
    const volScalarField& fallback,
    volScalarField& kappa,
    volScalarField& band
)
{
    const Vector<label>& D = mesh_.solutionD();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    scalarField& kappaCells = kappa.primitiveFieldRef();
    kappaCells = fallback.primitiveField();

    updateCellBoxes();

    // Volume fraction with the pure values snapped
    const scalar tol = 1e-6;
    volScalarField a
    (
        volScalarField::New("hfAlpha", mesh_, dimensionedScalar(dimless, 0))
    );
    {
        scalarField& aCells = a.primitiveFieldRef();
        forAll(aCells, celli)
        {
            const scalar f = min(max(alpha[celli], scalar(0)), scalar(1));
            aCells[celli] = f < tol ? 0 : (f > 1 - tol ? 1 : f);
        }
    }
    a.correctBoundaryConditions();

    // Band: mixed cells and pure cells next to the other phase
    scalarField& bandCells = band.primitiveFieldRef();
    bandCells = 0;
    forAll(a, celli)
    {
        if (a[celli] > 0 && a[celli] < 1)
        {
            bandCells[celli] = 1;
        }
    }
    forAll(own, facei)
    {
        if ((a[own[facei]] > 0.5) != (a[nei[facei]] > 0.5))
        {
            bandCells[own[facei]] = 1;
            bandCells[nei[facei]] = 1;
        }
    }
    forAll(a.boundaryField(), patchi)
    {
        const fvPatchScalarField& ap = a.boundaryField()[patchi];

        if (ap.coupled())
        {
            const scalarField an(ap.patchNeighbourField());
            const labelUList& fc = ap.patch().faceCells();

            forAll(fc, i)
            {
                if ((a[fc[i]] > 0.5) != (an[i] > 0.5))
                {
                    bandCells[fc[i]] = 1;
                }
            }
        }
    }

    // Stored cells: the band and the face layers around it
    band.correctBoundaryConditions();
    volScalarField stored("hfStored", band);
    scalarField& storedCells = stored.primitiveFieldRef();
    for (label layer = 0; layer < mesh_.nSolutionD() - 1; ++layer)
    {
        stored.correctBoundaryConditions();
        const scalarField s0(stored.primitiveField());

        forAll(own, facei)
        {
            if (s0[own[facei]] > 0.5 || s0[nei[facei]] > 0.5)
            {
                storedCells[own[facei]] = 1;
                storedCells[nei[facei]] = 1;
            }
        }
        forAll(stored.boundaryField(), patchi)
        {
            const fvPatchScalarField& sp = stored.boundaryField()[patchi];

            if (sp.coupled())
            {
                const scalarField sn(sp.patchNeighbourField());
                const labelUList& fc = sp.patch().faceCells();

                forAll(fc, i)
                {
                    if (sn[i] > 0.5)
                    {
                        storedCells[fc[i]] = 1;
                    }
                }
            }
        }
    }

    DynamicList<label> bandList(mesh_.nCells()/8 + 16);
    label nStored = 0;
    forAll(bandCells, celli)
    {
        if (bandCells[celli] > 0.5)
        {
            bandList.append(celli);
        }
        if (storedCells[celli] > 0.5)
        {
            ++nStored;
        }
    }

    if (returnReduce(bandList.size(), sumOp<label>()) == 0)
    {
        return;
    }

    // Lattice: the most common band cell size on each axis, aligned with
    // the cells of that size; graded and coarser cells are not on it.
    // Sizes are binned to 1e-4 relative and counted over all processors.
    auto bin = [](const scalar s)
    {
        return label(round(1e4*log(s)));
    };

    delta_ = Zero;
    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] < 0)
        {
            continue;
        }

        typedef HashTable<label, label, Hash<label>> countTable;
        countTable count;
        forAll(bandList, i)
        {
            count(bin(cellSpan_[bandList[i]][d]))++;
        }
        Pstream::mapCombineGather(count, plusEqOp<label>());
        Pstream::mapCombineScatter(count);

        label mode = labelMin, most = 0;
        forAllConstIter(countTable, count, iter)
        {
            if (iter() > most || (iter() == most && iter.key() < mode))
            {
                most = iter();
                mode = iter.key();
            }
        }

        // Mean size of the cells in that bin
        scalar sum = 0, n = 0;
        forAll(bandList, i)
        {
            const scalar s = cellSpan_[bandList[i]][d];
            if (bin(s) == mode)
            {
                sum += s;
                n += 1;
            }
        }
        reduce(sum, sumOp<scalar>());
        reduce(n, sumOp<scalar>());

        delta_[d] = n > 0 ? sum/n : 0;
    }

    auto onLattice = [&](const vector& span)
    {
        for (direction d = 0; d < 3; ++d)
        {
            if (D[d] > 0 && mag(span[d] - delta_[d]) > 1e-3*delta_[d])
            {
                return false;
            }
        }
        return true;
    };

    // Origin at the corner of the lattice cells of the band
    origin_ = point::uniform(vGreat);
    forAll(bandList, i)
    {
        const label celli = bandList[i];
        if (onLattice(cellSpan_[celli]))
        {
            origin_ = min(origin_, cellMin_[celli]);
        }
    }
    reduce(origin_, minOp<point>());

    if (origin_.x() == vGreat)
    {
        return;
    }

    // Walls on lattice faces mirror the columns (90 degree contact)
    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] < 0)
        {
            delta_[d] = bounds_.span()[d];
            origin_[d] = bounds_.min()[d];
            wallLow_[d] = 0;
            wallHigh_[d] = 1;
            mirrorLow_[d] = mirrorHigh_[d] = false;
        }
        else
        {
            const scalar lo = (bounds_.min()[d] - origin_[d])/delta_[d];
            const scalar hi = (bounds_.max()[d] - origin_[d])/delta_[d];
            wallLow_[d] = round(lo);
            wallHigh_[d] = round(hi);
            mirrorLow_[d] = mag(lo - wallLow_[d]) < 1e-6;
            mirrorHigh_[d] = mag(hi - wallHigh_[d]) < 1e-6;
        }
    }

    // Store the cells by lattice index; a coarser cell covers several
    // indices and is marked non-uniform
    resetTable(2*nStored);

    labelList cellIndex(mesh_.nCells(), -1);
    point bandMin(point::uniform(vGreat)), bandMax(point::uniform(-vGreat));

    forAll(storedCells, celli)
    {
        if (storedCells[celli] < 0.5)
        {
            continue;
        }

        const point& cMin = cellMin_[celli];
        const vector& span = cellSpan_[celli];
        latticeIndex k0, nk;
        bool uniform = true;

        for (direction d = 0; d < 3; ++d)
        {
            if (D[d] < 0)
            {
                k0[d] = 0;
                nk[d] = 1;
            }
            else
            {
                nk[d] = max(round(span[d]/delta_[d]), 1);
                k0[d] = round((cMin[d] - origin_[d])/delta_[d]);
                uniform = uniform && onLattice(span);
            }
        }

        label first = -1;
        for (label i = 0; i < nk[0]; ++i)
        {
            for (label j = 0; j < nk[1]; ++j)
            {
                for (label l = 0; l < nk[2]; ++l)
                {
                    const latticeIndex k({k0[0] + i, k0[1] + j, k0[2] + l});
                    const label index = insert(k, a[celli], uniform);

                    if (first < 0)
                    {
                        first = index;
                    }
                }
            }
        }

        if (bandCells[celli] > 0.5)
        {
            cellIndex[celli] = uniform ? first : -2;
            bandMin = min(bandMin, cMin);
            bandMax = max(bandMax, cMin + span);
        }
    }

    // Reach of the stencils of this processor's band, and of the
    // neighborhoods of its band cells
    const bool hasBand = bandMax.x() >= bandMin.x();

    List<boundBox> reaches(Pstream::nProcs(), boundBox::invertedBox);
    List<boundBox> neighborhoods(Pstream::nProcs(), boundBox::invertedBox);

    if (Pstream::parRun())
    {
        List<boundBox> bandBoxes(Pstream::nProcs(), boundBox::invertedBox);
        if (hasBand)
        {
            bandBoxes[Pstream::myProcNo()] = boundBox(bandMin, bandMax);
        }
        Pstream::gatherList(bandBoxes);
        Pstream::scatterList(bandBoxes);

        forAll(bandBoxes, proci)
        {
            const boundBox& bb = bandBoxes[proci];
            if (bb.min().x() <= bb.max().x())
            {
                reaches[proci] = boundBox
                (
                    bb.min() - (nHalf_ + 2)*delta_,
                    bb.max() + (nHalf_ + 2)*delta_
                );
                neighborhoods[proci] = boundBox
                (
                    bb.min() - 2*delta_,
                    bb.max() + 2*delta_
                );
            }
        }
    }

    // Band neighborhoods of the other processors
    {
        List<FixedList<scalar, 2>> values(keys_.size());
        forAll(values, i)
        {
            values[i][0] = f_[i];
            values[i][1] = uniform_[i];
        }

        List<latticeIndex> recvKeys;
        List<FixedList<scalar, 2>> recvValues;
        exchange(keys_, values, reaches, recvKeys, recvValues);

        forAll(recvKeys, i)
        {
            insert(recvKeys[i], recvValues[i][0], recvValues[i][1] > 0.5);
        }
    }

    // Heights where the columns hold one transition each
    columnState_.setSize(3*keys_.size());
    columnState_ = 0;
    columnS_.setSize(3*keys_.size());
    columnOrientation_.setSize(3*keys_.size());

    List<char> defined(mesh_.nCells(), char(0));
    label nHeight = 0, nMean = 0;
    const label nBand = bandList.size();

    forAll(bandList, i)
    {
        const label celli = bandList[i];

        scalar K;
        if
        (
            cellIndex[celli] >= 0
         && heightCurvature(keys_[cellIndex[celli]], nHat[celli], K)
        )
        {
            kappaCells[celli] = K;
            defined[celli] = 1;
            ++nHeight;
        }
    }

    // A band cell without heights takes the mean of the neighboring heights
    // where they are defined in most of its band neighbors, including those
    // of the other processors. Per stored entry: -1 not a band cell,
    // 0 without a curvature, 1 with one.
    List<signed char> state(keys_.size(), static_cast<signed char>(-1));
    scalarList value(keys_.size(), scalar(0));
    {
        DynamicList<latticeIndex> keys;
        DynamicList<FixedList<scalar, 2>> values;

        forAll(bandList, i)
        {
            const label celli = bandList[i];
            const label e = cellIndex[celli];

            if (e >= 0)
            {
                keys.append(keys_[e]);
                values.append
                (
                    FixedList<scalar, 2>
                    (
                        {kappaCells[celli], scalar(defined[celli])}
                    )
                );

                if (state[e] < 0)
                {
                    state[e] = defined[celli];
                    value[e] = kappaCells[celli];
                }
            }
        }

        List<latticeIndex> recvKeys;
        List<FixedList<scalar, 2>> recvValues;
        exchange(keys, values, neighborhoods, recvKeys, recvValues);

        forAll(recvKeys, i)
        {
            const label e = insert(recvKeys[i], 0, false);

            if (e >= state.size())
            {
                state.setSize(e + 1, static_cast<signed char>(-1));
                value.setSize(e + 1, scalar(0));
            }
            if (state[e] < 0)
            {
                state[e] = recvValues[i][1] > 0.5;
                value[e] = recvValues[i][0];
            }
        }
    }

    // Lattice offsets of the neighborhood in the solution directions
    latticeIndex offsets[27];
    label nOffsets = 0;
    for (label i = -1; i <= 1; ++i)
    {
        for (label j = -1; j <= 1; ++j)
        {
            for (label l = -1; l <= 1; ++l)
            {
                const latticeIndex o({i, j, l});

                bool inPlane = true;
                for (direction d = 0; d < 3; ++d)
                {
                    inPlane = inPlane && (D[d] > 0 || o[d] == 0);
                }
                if (inPlane)
                {
                    offsets[nOffsets++] = o;
                }
            }
        }
    }

    for (label sweep = 0; sweep < 2; ++sweep)
    {
        forAll(bandList, i)
        {
            const label celli = bandList[i];
            const label e0 = cellIndex[celli];

            if (e0 < 0 || defined[celli])
            {
                continue;
            }

            const latticeIndex k(keys_[e0]);
            scalar sum = 0;
            label nDefined = 0, nNeighbors = 0;

            for (label oi = 0; oi < nOffsets; ++oi)
            {
                latticeIndex kk;
                for (direction d = 0; d < 3; ++d)
                {
                    kk[d] = k[d] + offsets[oi][d];
                }

                if (kk == k)
                {
                    continue;
                }

                const label e = findPacked(pack(kk));
                if (e >= 0 && state[e] >= 0)
                {
                    ++nNeighbors;
                    if (state[e] > 0)
                    {
                        sum += value[e];
                        ++nDefined;
                    }
                }
            }

            if (2*nDefined > nNeighbors)
            {
                kappaCells[celli] = sum/nDefined;
                defined[celli] = 1;
                state[e0] = 1;
                value[e0] = sum/nDefined;
                ++nMean;
            }
        }
    }

    kappa.correctBoundaryConditions();

    Info<< "Height-function curvature: "
        << returnReduce(nHeight, sumOp<label>()) << " heights, "
        << returnReduce(nMean, sumOp<label>()) << " means of "
        << returnReduce(nBand, sumOp<label>()) << " band cells" << endl;
}


// ************************************************************************* //

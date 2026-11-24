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

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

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

    const indexTable::const_iterator iter = index_.find(k);

    return iter == index_.end() ? -1 : iter();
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


Foam::heightFunctionCurvature::latticeIndex
Foam::heightFunctionCurvature::offset
(
    const latticeIndex& k,
    const label axis,
    const label n
) const
{
    latticeIndex result(k);
    result[axis] += n;
    return result;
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

    // Values along the column; cells that are not stored continue the phase
    // of the last stored cell
    const label n = 2*nHalf_ + 1;
    FixedList<scalar, 2*nHalf_ + 1> v;
    v[nHalf_] = f_[i0];

    for (label dir = -1; dir <= 1; dir += 2)
    {
        scalar last = f_[i0];

        for (label m = 1; m <= nHalf_; ++m)
        {
            const label i = find(offset(k, axis, dir*m));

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
    DynamicList<label> axes(3);
    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] > 0)
        {
            axes.append(d);
        }
    }
    for (label i = 1; i < axes.size(); ++i)
    {
        for (label j = i; j > 0 && mag(n[axes[j]]) > mag(n[axes[j - 1]]); --j)
        {
            Swap(axes[j], axes[j - 1]);
        }
    }

    scalar dMin = vGreat;
    forAll(axes, i)
    {
        dMin = min(dMin, delta_[axes[i]]);
    }

    forAll(axes, ai)
    {
        const label axis = axes[ai];

        labelList t;
        forAll(axes, i)
        {
            if (axes[i] != axis)
            {
                t.append(axes[i]);
            }
        }

        const label nj = t.size() == 2 ? 1 : 0;

        FixedList<FixedList<scalar, 3>, 3> h;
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

                scalar s;
                label orientation;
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


Foam::List<Foam::heightFunctionCurvature::latticeIndex>
Foam::heightFunctionCurvature::neighborhood() const
{
    const Vector<label>& D = mesh_.solutionD();
    DynamicList<latticeIndex> offsets(27);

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
                    offsets.append(o);
                }
            }
        }
    }

    return List<latticeIndex>(offsets);
}


void Foam::heightFunctionCurvature::exchange
(
    const List<latticeIndex>& keys,
    const List<FixedList<scalar, 2>>& values,
    const boundBox& reach,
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

    List<boundBox> reaches(Pstream::nProcs());
    reaches[Pstream::myProcNo()] = reach;
    Pstream::gatherList(reaches);
    Pstream::scatterList(reaches);

    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    for (label proci = 0; proci < Pstream::nProcs(); ++proci)
    {
        if (proci == Pstream::myProcNo())
        {
            continue;
        }

        DynamicList<latticeIndex> sendKeys;
        DynamicList<FixedList<scalar, 2>> sendValues;

        forAll(keys, i)
        {
            if (reaches[proci].contains(center(keys[i])))
            {
                sendKeys.append(keys[i]);
                sendValues.append(values[i]);
            }
        }

        UOPstream os(proci, pBufs);
        os << sendKeys << sendValues;
    }

    pBufs.finishedSends();

    DynamicList<latticeIndex> allKeys;
    DynamicList<FixedList<scalar, 2>> allValues;

    for (label proci = 0; proci < Pstream::nProcs(); ++proci)
    {
        if (proci == Pstream::myProcNo())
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

    kappa.primitiveFieldRef() = fallback.primitiveField();

    axes_.clear();
    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] > 0)
        {
            axes_.append(d);
        }
    }

    // Volume fraction with the pure values snapped
    const scalar tol = 1e-6;
    volScalarField a
    (
        volScalarField::New("hfAlpha", mesh_, dimensionedScalar(dimless, 0))
    );
    forAll(a, celli)
    {
        const scalar f = min(max(alpha[celli], scalar(0)), scalar(1));
        a[celli] = f < tol ? 0 : (f > 1 - tol ? 1 : f);
    }
    a.correctBoundaryConditions();

    // Band: mixed cells and pure cells next to the other phase
    band.primitiveFieldRef() = 0;
    forAll(a, celli)
    {
        if (a[celli] > 0 && a[celli] < 1)
        {
            band[celli] = 1;
        }
    }
    forAll(own, facei)
    {
        if ((a[own[facei]] > 0.5) != (a[nei[facei]] > 0.5))
        {
            band[own[facei]] = 1;
            band[nei[facei]] = 1;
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
                    band[fc[i]] = 1;
                }
            }
        }
    }

    // Stored cells: the band and nSolutionD face layers around it
    band.correctBoundaryConditions();
    volScalarField stored("hfStored", band);
    for (label layer = 0; layer < 2*mesh_.nSolutionD(); ++layer)
    {
        stored.correctBoundaryConditions();
        const scalarField s0(stored.primitiveField());

        forAll(own, facei)
        {
            if (s0[own[facei]] > 0.5 || s0[nei[facei]] > 0.5)
            {
                stored[own[facei]] = 1;
                stored[nei[facei]] = 1;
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
                        stored[fc[i]] = 1;
                    }
                }
            }
        }
    }

    // Lattice: the most common band cell size on each axis, aligned with
    // the cells of that size; graded and coarser cells are not on it
    const pointField& points = mesh_.points();
    const labelListList& cellPoints = mesh_.cellPoints();

    auto cellBox = [&](const label celli)
    {
        return boundBox(pointField(points, cellPoints[celli]), false);
    };

    const boundBox bounds(points, true);

    // Sizes binned to 1e-4 relative, counted over all processors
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
        forAll(band, celli)
        {
            if (band[celli] > 0.5)
            {
                count(bin(cellBox(celli).span()[d]))++;
            }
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
        forAll(band, celli)
        {
            if (band[celli] > 0.5)
            {
                const scalar s = cellBox(celli).span()[d];
                if (bin(s) == mode)
                {
                    sum += s;
                    n += 1;
                }
            }
        }
        reduce(sum, sumOp<scalar>());
        reduce(n, sumOp<scalar>());

        delta_[d] = n > 0 ? sum/n : 0;
    }

    if (returnReduce(band.primitiveField().size(), sumOp<label>()) == 0)
    {
        return;
    }

    auto onLattice = [&](const boundBox& bb)
    {
        for (direction d = 0; d < 3; ++d)
        {
            if (D[d] > 0 && mag(bb.span()[d] - delta_[d]) > 1e-3*delta_[d])
            {
                return false;
            }
        }
        return true;
    };

    // Origin at the corner of the lattice cells of the band
    origin_ = point::uniform(vGreat);
    forAll(band, celli)
    {
        if (band[celli] > 0.5)
        {
            const boundBox bb(cellBox(celli));
            if (onLattice(bb))
            {
                origin_ = min(origin_, bb.min());
            }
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
            delta_[d] = bounds.span()[d];
            origin_[d] = bounds.min()[d];
            wallLow_[d] = 0;
            wallHigh_[d] = 1;
            mirrorLow_[d] = mirrorHigh_[d] = false;
        }
        else
        {
            const scalar lo = (bounds.min()[d] - origin_[d])/delta_[d];
            const scalar hi = (bounds.max()[d] - origin_[d])/delta_[d];
            wallLow_[d] = round(lo);
            wallHigh_[d] = round(hi);
            mirrorLow_[d] = mag(lo - wallLow_[d]) < 1e-6;
            mirrorHigh_[d] = mag(hi - wallHigh_[d]) < 1e-6;
        }
    }

    // Store the cells by lattice index; a coarser cell covers several
    // indices and is marked non-uniform
    index_.clear();
    keys_.clear();
    f_.clear();
    uniform_.clear();

    labelList cellIndex(mesh_.nCells(), -1);
    point bandMin(point::uniform(vGreat)), bandMax(point::uniform(-vGreat));

    forAll(stored, celli)
    {
        if (stored[celli] < 0.5)
        {
            continue;
        }

        const boundBox bb(cellBox(celli));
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
                nk[d] = max(round(bb.span()[d]/delta_[d]), 1);
                k0[d] = round((bb.min()[d] - origin_[d])/delta_[d]);
                uniform = uniform && onLattice(bb);
            }
        }

        for (label i = 0; i < nk[0]; ++i)
        {
            for (label j = 0; j < nk[1]; ++j)
            {
                for (label l = 0; l < nk[2]; ++l)
                {
                    const latticeIndex k({k0[0] + i, k0[1] + j, k0[2] + l});

                    if (!index_.found(k))
                    {
                        index_.insert(k, f_.size());
                        keys_.append(k);
                        f_.append(a[celli]);
                        uniform_.append(uniform);
                    }
                }
            }
        }

        if (band[celli] > 0.5)
        {
            cellIndex[celli] = uniform ? index_[k0] : -2;
            bandMin = min(bandMin, bb.min());
            bandMax = max(bandMax, bb.max());
        }
    }

    // Reach of the stencils of this processor's band
    const vector margin((nHalf_ + 2)*delta_);
    const boundBox reach
    (
        bandMax.x() < bandMin.x()
      ? boundBox::invertedBox
      : boundBox(bandMin - margin, bandMax + margin)
    );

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
        exchange(keys_, values, reach, recvKeys, recvValues);

        forAll(recvKeys, i)
        {
            if (!index_.found(recvKeys[i]))
            {
                index_.insert(recvKeys[i], f_.size());
                keys_.append(recvKeys[i]);
                f_.append(recvValues[i][0]);
                uniform_.append(recvValues[i][1] > 0.5);
            }
        }
    }

    // Heights where the columns hold one transition each
    labelList defined(mesh_.nCells(), 0);
    label nHeight = 0, nMean = 0, nBand = 0;

    forAll(cellIndex, celli)
    {
        if (cellIndex[celli] == -1)
        {
            continue;
        }

        ++nBand;

        scalar K;
        if
        (
            cellIndex[celli] >= 0
         && heightCurvature(keys_[cellIndex[celli]], nHat[celli], K)
        )
        {
            kappa[celli] = K;
            defined[celli] = 1;
            ++nHeight;
        }
    }

    // A band cell without heights takes the mean of the neighboring heights
    // where they are defined in most of its band neighbors, including those
    // of the other processors
    HashTable<FixedList<scalar, 2>, latticeIndex, latticeIndex::Hash<>>
        curvatures;
    {
        DynamicList<latticeIndex> keys;
        DynamicList<FixedList<scalar, 2>> values;

        forAll(cellIndex, celli)
        {
            if (cellIndex[celli] >= 0)
            {
                const FixedList<scalar, 2> v
                (
                    {kappa[celli], scalar(defined[celli])}
                );
                keys.append(keys_[cellIndex[celli]]);
                values.append(v);
                curvatures.insert(keys_[cellIndex[celli]], v);
            }
        }

        List<latticeIndex> recvKeys;
        List<FixedList<scalar, 2>> recvValues;
        exchange(keys, values, reach, recvKeys, recvValues);

        forAll(recvKeys, i)
        {
            curvatures.insert(recvKeys[i], recvValues[i]);
        }
    }

    const List<latticeIndex> offsets(neighborhood());

    for (label sweep = 0; sweep < 2; ++sweep)
    {
        forAll(cellIndex, celli)
        {
            if (cellIndex[celli] < 0 || defined[celli])
            {
                continue;
            }

            const latticeIndex& k = keys_[cellIndex[celli]];
            scalar sum = 0;
            label nDefined = 0, nNeighbors = 0;

            forAll(offsets, oi)
            {
                latticeIndex kk;
                for (direction d = 0; d < 3; ++d)
                {
                    kk[d] = k[d] + offsets[oi][d];
                }

                const auto iter = curvatures.find(kk);
                if (iter != curvatures.end() && kk != k)
                {
                    ++nNeighbors;
                    if (iter()[1] > 0.5)
                    {
                        sum += iter()[0];
                        ++nDefined;
                    }
                }
            }

            if (2*nDefined > nNeighbors)
            {
                kappa[celli] = sum/nDefined;
                defined[celli] = 1;
                curvatures.set(k, FixedList<scalar, 2>({sum/nDefined, 1}));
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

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

#include "interfaceLattice.H"
#include "cellBoxes.H"
#include "PstreamBuffers.H"
#include "HashTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::interfaceLattice::onLattice(const vector& span) const
{
    const Vector<label>& D = mesh_.solutionD();

    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] > 0 && mag(span[d] - delta_[d]) > 1e-3*delta_[d])
        {
            return false;
        }
    }
    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfaceLattice::interfaceLattice(const fvMesh& mesh)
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

bool Foam::interfaceLattice::setLattice(const labelUList& bandCells)
{
    const Vector<label>& D = mesh_.solutionD();
    const cellBoxes& boxes = cellBoxes::New(mesh_);
    const boundBox& bounds = mesh_.bounds();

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
        forAll(bandCells, i)
        {
            count(bin(boxes.span(bandCells[i])[d]))++;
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
        forAll(bandCells, i)
        {
            const scalar s = boxes.span(bandCells[i])[d];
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

    // Origin at the corner of the lattice cells of the band
    origin_ = point::uniform(vGreat);
    forAll(bandCells, i)
    {
        const label celli = bandCells[i];
        if (onLattice(boxes.span(celli)))
        {
            origin_ = min(origin_, boxes.min()[celli]);
        }
    }
    reduce(origin_, minOp<point>());

    if (origin_.x() == vGreat)
    {
        return false;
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

    return true;
}


void Foam::interfaceLattice::clear(const label n)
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


Foam::label Foam::interfaceLattice::insert
(
    const index& k,
    const scalar f,
    const bool uniform
)
{
    // Keep the table at most half full
    if (2*(keys_.size() + 1) > slotKey_.size())
    {
        const List<index> keys(keys_);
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


Foam::label Foam::interfaceLattice::insert
(
    const point& cellMin,
    const vector& cellSpan,
    const scalar f,
    bool& uniform
)
{
    const Vector<label>& D = mesh_.solutionD();

    index k0, nk;
    uniform = true;

    for (direction d = 0; d < 3; ++d)
    {
        if (D[d] < 0)
        {
            k0[d] = 0;
            nk[d] = 1;
        }
        else
        {
            nk[d] = max(round(cellSpan[d]/delta_[d]), 1);
            k0[d] = round((cellMin[d] - origin_[d])/delta_[d]);
            uniform = uniform && onLattice(cellSpan);
        }
    }

    label first = -1;
    for (label i = 0; i < nk[0]; ++i)
    {
        for (label j = 0; j < nk[1]; ++j)
        {
            for (label l = 0; l < nk[2]; ++l)
            {
                const index k({k0[0] + i, k0[1] + j, k0[2] + l});
                const label entryi = insert(k, f, uniform);

                if (first < 0)
                {
                    first = entryi;
                }
            }
        }
    }

    return first;
}


Foam::point Foam::interfaceLattice::center(const index& k) const
{
    return point
    (
        origin_.x() + (k[0] + 0.5)*delta_.x(),
        origin_.y() + (k[1] + 0.5)*delta_.y(),
        origin_.z() + (k[2] + 0.5)*delta_.z()
    );
}


void Foam::interfaceLattice::exchange
(
    const UList<index>& keys,
    const UList<FixedList<scalar, 2>>& values,
    const List<boundBox>& boxes,
    List<index>& recvKeys,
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

        DynamicList<index> sendKeys;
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

    DynamicList<index> allKeys;
    DynamicList<FixedList<scalar, 2>> allValues;

    for (label proci = 0; proci < Pstream::nProcs(); ++proci)
    {
        if (proci == Pstream::myProcNo() || recvSizes[proci] == 0)
        {
            continue;
        }

        UIPstream is(proci, pBufs);
        const List<index> k(is);
        const List<FixedList<scalar, 2>> v(is);

        allKeys.append(k);
        allValues.append(v);
    }

    recvKeys.transfer(allKeys);
    recvValues.transfer(allValues);
}


// ************************************************************************* //

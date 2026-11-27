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

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

inline int64_t Foam::interfaceLattice::pack(const index& k)
{
    const int64_t offset = int64_t(1) << 20;

    return
        ((int64_t(k[0]) + offset) << 42)
      | ((int64_t(k[1]) + offset) << 21)
      | (int64_t(k[2]) + offset);
}


inline uint64_t Foam::interfaceLattice::firstSlot
(
    const int64_t key,
    const uint64_t mask
)
{
    uint64_t h = uint64_t(key);
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return h & mask;
}


inline Foam::label Foam::interfaceLattice::findPacked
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


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline Foam::label Foam::interfaceLattice::find(index k) const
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


inline Foam::label Foam::interfaceLattice::findStored(const index& k) const
{
    return findPacked(pack(k));
}


// ************************************************************************* //

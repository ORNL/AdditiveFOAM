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

Class
    Foam::interfaceLattice

Description
    Cells of an interface band on the lattice of its uniform hexahedral
    cells, stored in an open-addressing table keyed by the packed lattice
    index. The lattice takes the most common size of the band cells on each
    axis and is aligned with the cells of that size; a graded or coarser cell
    is not on it and is stored as non-uniform at the indices it covers.
    Indices beyond a wall on a lattice face are mirrored into the mesh
    (90 degree contact angle). Entries are exchanged between processors by
    position.

SourceFiles
    interfaceLatticeI.H
    interfaceLattice.C

\*---------------------------------------------------------------------------*/

#ifndef interfaceLattice_H
#define interfaceLattice_H

#include "fvMesh.H"
#include "boundBox.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class interfaceLattice Declaration
\*---------------------------------------------------------------------------*/

class interfaceLattice
{
public:

    typedef FixedList<label, 3> index;


private:

    // Private Data

        const fvMesh& mesh_;

        // Lattice

            point origin_;

            vector delta_;

            Vector<label> wallLow_;

            Vector<label> wallHigh_;

            FixedList<bool, 3> mirrorLow_;

            FixedList<bool, 3> mirrorHigh_;

        // Stored cells: open-addressing table of packed lattice indices

            List<int64_t> slotKey_;

            labelList slotValue_;

            DynamicList<index> keys_;

            DynamicList<scalar> f_;

            DynamicList<char> uniform_;


    // Private Member Functions

        static inline int64_t pack(const index& k);

        //- First slot of a packed key in a table of mask + 1 slots
        static inline uint64_t firstSlot
        (
            const int64_t key,
            const uint64_t mask
        );

        //- Index of the stored entry with this packed key; -1 if none
        inline label findPacked(const int64_t key) const;

        //- True for a cell extent of the lattice spacing
        bool onLattice(const vector& span) const;


public:

    // Constructors

        interfaceLattice(const fvMesh& mesh);


    // Member Functions

        //- Set the lattice from the cells of the band; false if none of
        //  them is uniform
        bool setLattice(const labelUList& bandCells);

        //- Size the table for n entries and clear it
        void clear(const label n);

        //- Insert a new entry; return its index, or the existing index
        label insert(const index& k, const scalar f, const bool uniform);

        //- Insert the indices covered by a cell of the given corner and
        //  extent; return the first entry and whether the cell is on the
        //  lattice
        label insert
        (
            const point& cellMin,
            const vector& cellSpan,
            const scalar f,
            bool& uniform
        );

        //- Index of the stored entry at k, mirrored into the mesh; -1 if none
        inline label find(index k) const;

        //- Index of the stored entry at k; -1 if none
        inline label findStored(const index& k) const;

        point center(const index& k) const;

        //- Send the entries inside the boxes of the other processors and
        //  return what they send
        void exchange
        (
            const UList<index>& keys,
            const UList<FixedList<scalar, 2>>& values,
            const List<boundBox>& boxes,
            List<index>& recvKeys,
            List<FixedList<scalar, 2>>& recvValues
        ) const;

        const vector& delta() const
        {
            return delta_;
        }

        const DynamicList<index>& keys() const
        {
            return keys_;
        }

        const DynamicList<scalar>& f() const
        {
            return f_;
        }

        const DynamicList<char>& uniform() const
        {
            return uniform_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "interfaceLatticeI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

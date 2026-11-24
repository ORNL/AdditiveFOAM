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
    Foam::heightFunctionCurvature

Description
    Interface curvature from height functions on the lattice of the uniform
    hexahedral cells of the interface band. A band cell without consistent
    heights takes the mean of its neighbors where most of them have
    heights, and keeps the given fallback curvature otherwise.

    The cells within 2*nSolutionD face layers of the band are stored in a
    hash table keyed by their lattice index; cells beyond are pure and are
    inferred along a column. Each processor receives the stored cells of the
    other processors within reach of its band. Columns are mirrored at the
    bounding box of the mesh (90 degree contact angle).

SourceFiles
    heightFunctionCurvature.C

\*---------------------------------------------------------------------------*/

#ifndef heightFunctionCurvature_H
#define heightFunctionCurvature_H

#include "volFields.H"
#include "HashTable.H"

namespace Foam
{

class heightFunctionCurvature
{
public:

    typedef FixedList<label, 3> latticeIndex;


private:

    typedef HashTable<label, latticeIndex, latticeIndex::Hash<>> indexTable;

    // Private Data

        const fvMesh& mesh_;

        //- Longest half-column: on the dominant axis the 3x3 stencil spans
        //  up to 2 cells of height and a column transition up to 3 cells,
        //  plus a pure end cell
        static const label nHalf_ = 5;

        point origin_;

        vector delta_;

        //- Lattice indices of the domain walls and whether they lie on
        //  lattice faces
        Vector<label> wallLow_;

        Vector<label> wallHigh_;

        FixedList<bool, 3> mirrorLow_;

        FixedList<bool, 3> mirrorHigh_;

        //- Solution directions
        DynamicList<label> axes_;

        indexTable index_;

        DynamicList<latticeIndex> keys_;

        DynamicList<scalar> f_;

        DynamicList<bool> uniform_;


    // Private Member Functions

        //- Index of the stored entry at k, mirrored into the mesh; -1 if none
        label find(latticeIndex k) const;

        point center(const latticeIndex& k) const;

        latticeIndex offset
        (
            const latticeIndex& k,
            const label axis,
            const label n
        ) const;

        //- Interface position along axis from the center of k and the
        //  orientation (+1 metal below, -1 metal above); false if the column
        //  does not hold one complete transition
        bool column
        (
            const latticeIndex& k,
            const label axis,
            scalar& s,
            label& orientation
        ) const;

        //- Height-function curvature of the band cell k
        bool heightCurvature
        (
            const latticeIndex& k,
            const vector& n,
            scalar& kappa
        ) const;

        //- Lattice offsets of the 3^d neighborhood
        List<latticeIndex> neighborhood() const;

        //- Send the entries to the processors whose band is within reach of
        //  them, and return what the others send
        void exchange
        (
            const List<latticeIndex>& keys,
            const List<FixedList<scalar, 2>>& values,
            const boundBox& reach,
            List<latticeIndex>& recvKeys,
            List<FixedList<scalar, 2>>& recvValues
        ) const;


public:

    // Constructors

        heightFunctionCurvature(const fvMesh& mesh);


    // Member Functions

        //- Curvature (positive for a convex metal surface) in the band cells,
        //  the fallback elsewhere, and band = 1 in the band cells
        void curvature
        (
            const volScalarField& alpha,
            const volVectorField& nHat,
            const volScalarField& fallback,
            volScalarField& kappa,
            volScalarField& band
        );
};

} // End namespace Foam

#endif

// ************************************************************************* //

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

    The cells within nSolutionD - 1 face layers of the band, which hold the
    first cell of every column of a stencil, are stored in an
    open-addressing table keyed by their packed lattice index; cells beyond
    are pure and are inferred along a column. Each processor receives the
    stored cells of the other processors within reach of its band. Columns
    are mirrored at the bounding box of the mesh (90 degree contact angle).

    The height of a column is evaluated once per stored cell and axis.

SourceFiles
    heightFunctionCurvature.C

\*---------------------------------------------------------------------------*/

#ifndef heightFunctionCurvature_H
#define heightFunctionCurvature_H

#include "volFields.H"
#include "interfaceLattice.H"

namespace Foam
{

class heightFunctionCurvature
{
public:

    typedef interfaceLattice::index latticeIndex;


private:

    // Private Data

        const fvMesh& mesh_;

        //- Longest half-column: where both slopes of the surface are near 1
        //  a corner column of the 3x3 stencil crosses the interface up to
        //  3.5 cells from the row of the cell, in a transition of up to
        //  5 cells, plus a pure end cell
        static const label nHalf_ = 7;

        //- Stored cells of the band and their neighborhood
        interfaceLattice lattice_;

        // Column heights by stored cell and axis: 0 unknown, 1 none, 2 valid

            mutable List<char> columnState_;

            mutable scalarList columnS_;

            mutable List<signed char> columnOrientation_;


    // Private Member Functions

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

        bool evaluateColumn
        (
            const label i0,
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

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
    Foam::rayTracer

Description
    Rays of a vertical beam traced through their reflections off the metal
    surface. The rays start on raysPerCell x raysPerCell points of each cell
    column under the beam and carry the power of the beam profile there.

    The surface is where the metal fraction, interpolated trilinearly between
    cell centers, crosses one half. Its normal at a hit is the gradient of
    the plane fitted to the metal fraction by least squares over the cells
    within a few cells of the hit, with Gaussian weights.

    The metal fractions of the cells inside the box of the beams, from below
    the lowest to above the highest surface cell, are held in one block on
    all processors, so that rays go from cell to cell without a mesh search.
    The block has the most common size of the surface cells; cells of
    another size are left out of it. Each processor traces a share of the
    rays, and every processor adds all deposits to its own cells in the
    order of the rays, so the result does not depend on the decomposition.

    A ray carries the electric field amplitudes of two waves of orthogonal
    linear polarization and half the power each, as an unpolarized beam. At
    a hit their s and p parts, normal to and in the plane of incidence,
    reflect with the reflection coefficients of the absorption model, and
    the power they lose is absorbed; for a model without reflection
    coefficients the absorbed part is the absorptivity at the incidence
    angle. The absorbed part goes to the first cell more than half full of
    metal from the hit along the normal. A ray ends at its last allowed
    reflection, below a thousandth of its power, or where it leaves the
    block; what it still carries counts as reflected.

SourceFiles
    rayTracer.C

\*---------------------------------------------------------------------------*/

#ifndef rayTracer_H
#define rayTracer_H

#include "volFields.H"
#include "labelVector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class heatSourceModel;
class absorptionModel;

/*---------------------------------------------------------------------------*\
                          Class rayTracer Declaration
\*---------------------------------------------------------------------------*/

class rayTracer
{
    // Private Data

        const fvMesh& mesh_;

        //- Corner of cell (0 0 0) of the block and the cell size
        point origin_;
        vector delta_;

        //- Number of cells of the block in each direction
        labelVector n_;

        //- Metal fraction of the block cells, zero for trace metal and -1
        //  for a cell left out
        scalarField f_;

        //- Cell of this processor, -1 for a cell of another processor
        labelField cell_;


    // Private Member Functions

        //- Position in the block of the cell at k, -1 outside
        inline label find(const labelVector& k) const;

        //- Metal fraction at a point, interpolated between cell centers; a
        //  cell left out is metal beside a cell more than half full and gas
        //  otherwise
        scalar alpha(const point& p) const;

        //- Unit normal toward the gas at a point of the surface; the
        //  reverse of the ray direction d where it cannot be fitted
        vector normal(const point& p, const vector& d) const;

        //- Record the absorbed power of a hit in the cell at k
        void deposit
        (
            labelVector k,
            const vector& n,
            const scalar power,
            DynamicList<label>& cells,
            DynamicList<scalar>& powers
        ) const;

        //- Trace one ray and record its deposits; return the power it
        //  leaves in the metal
        scalar trace
        (
            point p,
            vector d,
            labelVector k,
            const scalar power,
            const absorptionModel& absorption,
            const scalar aspectRatio,
            const label maxReflections,
            DynamicList<label>& cells,
            DynamicList<scalar>& powers
        ) const;


public:

    // Constructors

        //- Construct from the metal fraction and the box of the beams
        rayTracer(const volScalarField& alpha, const boundBox& box);

        //- Disallow default bitwise copy construction
        rayTracer(const rayTracer&) = delete;


    // Member Functions

        //- Add the absorbed power of a beam per volume of the cells of
        //  this processor to qDot; return the absorbed and the reflected
        //  power of the beam
        void trace
        (
            const point& position,
            const scalar power,
            const heatSourceModel& heatSource,
            const absorptionModel& absorption,
            const scalar aspectRatio,
            const label maxReflections,
            const label raysPerCell,
            scalarField& qDot,
            scalar& absorbedPower,
            scalar& reflectedPower
        ) const;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const rayTracer&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

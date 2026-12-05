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

#ifndef movingHeatSource_H
#define movingHeatSource_H

#include "absorptionModel.H"
#include "heatSourceModel.H"
#include "movingBeam.H"
#include "referenceDimensions.H"
#include "rayTracer.H"
#include "volFields.H"

namespace Foam
{

class movingHeatSource
{
    word name_;
    const fvMesh& mesh_;
    movingBeam beam_;
    autoPtr<absorptionModel> absorption_;
    autoPtr<heatSourceModel> heatSource_;
    referenceDimensions references_;

    //- Reflections a ray is traced through; 0 for the first hit only
    label maxReflections_;

    //- Rays per cell width in each direction when traced
    label raysPerCell_;
public:

    movingHeatSource
    (
        const word& name,
        const dictionary& sourceDict,
        const fvMesh& mesh
    );

    movingHeatSource(const movingHeatSource&) = delete;

    inline const word& name() const
    {
        return name_;
    }

    inline movingBeam& beam()
    {
        return beam_;
    }

    inline const movingBeam& beam() const
    {
        return beam_;
    }

    inline const heatSourceModel& heatSource() const
    {
        return heatSource_();
    }

    void update();

    tmp<volScalarField> qDot() const;

    //- Absorbed power as a flux through the given surface cells, distributed
    //  by the beam-plane profile over their horizontal areas
    tmp<volScalarField> qDot
    (
        const labelUList& surfaceCells,
        const scalarField& cosTheta,
        scalar& absorbedPower,
        scalar& reflectedPower
    ) const;

    //- Absorbed power of the rays traced through their reflections off the
    //  metal surface
    tmp<volScalarField> qDot
    (
        const rayTracer& tracer,
        scalar& absorbedPower,
        scalar& reflectedPower
    ) const;

    //- Absorption model
    const absorptionModel& absorption() const
    {
        return absorption_();
    }

    label maxReflections() const
    {
        return maxReflections_;
    }

    void operator=(const movingHeatSource&) = delete;
};

} // End namespace Foam

#endif

// ************************************************************************* //

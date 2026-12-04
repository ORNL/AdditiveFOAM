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
Class
    Foam::surfaceTemperature

Description
    Temperature at the metal surface. A cell holds the temperature of its
    metal, which belongs at the metal centroid. In the cells that carry the
    interface, the plane that cuts the bounding box of the cell at its metal
    fraction gives the metal centroid and the mean depth of the metal below
    the surface. The temperature is carried from the centroid to the surface
    along the interface normal with the least-squares gradient over the face
    neighbors, limited to the largest difference from a neighbor.

SourceFiles
    surfaceTemperature.C

\*---------------------------------------------------------------------------*/

#ifndef surfaceTemperature_H
#define surfaceTemperature_H

#include "volFields.H"
#include "PackedBoolList.H"

namespace Foam
{

class surfaceTemperature
{
    // Private Data

        const volScalarField& T_;

        //- Cells that carry the interface
        PackedBoolList interfaceCells_;

        //- Surface temperature in the interface cells, cell temperature
        //  elsewhere
        scalarField Ts_;


public:

    // Constructors

        //- Construct from the metal fraction, its bounded value and the
        //  temperature
        surfaceTemperature
        (
            const volScalarField& alpha1,
            const volScalarField& alpha1c,
            const volScalarField& T
        );


    // Member Functions

        //- Cells that carry the interface
        const PackedBoolList& interfaceCells() const
        {
            return interfaceCells_;
        }

        //- Surface temperature in the interface cells, the mean of the
        //  interface neighbors in the liquid cells beside them, cell
        //  temperature elsewhere
        tmp<volScalarField> T(const volScalarField& alphaLiquid) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //

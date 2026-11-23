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
    Foam::functionObjects::meltedFraction

Description
    Writes alpha.melted, the volume fraction of each cell occupied by metal
    that has been liquid. With an alpha.metal field it is limited by the metal
    in the cell; otherwise the cell is taken to be metal.

Usage
    \verbatim
    meltedFraction
    {
        type    meltedFraction;
        libs    ("libadditiveFoamFunctionObjects.so");
    }
    \endverbatim

SourceFiles
    meltedFraction.C

\*---------------------------------------------------------------------------*/

#ifndef meltedFraction_H
#define meltedFraction_H

#include "fvMeshFunctionObject.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

class meltedFraction
:
    public fvMeshFunctionObject
{
    // Private Data

        volScalarField alphaMelted_;


public:

    TypeName("meltedFraction");


    // Constructors

        meltedFraction
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );

        //- Disallow default bitwise copy construction
        meltedFraction(const meltedFraction&) = delete;


    // Member Functions

        virtual wordList fields() const;

        virtual bool execute();

        //- Write alpha.melted at write times
        virtual bool write();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const meltedFraction&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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

#include "meltedFraction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(meltedFraction, 0);
    addToRunTimeSelectionTable(functionObject, meltedFraction, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::meltedFraction::meltedFraction
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    alphaMelted_
    (
        IOobject
        (
            IOobject::groupName("alpha", "melted"),
            runTime.name(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::wordList Foam::functionObjects::meltedFraction::fields() const
{
    return wordList{IOobject::groupName("alpha", "solid")};
}


bool Foam::functionObjects::meltedFraction::execute()
{
    const volScalarField& alphaSolid =
        mesh_.lookupObject<volScalarField>(IOobject::groupName("alpha", "solid"));

    const word metalName(IOobject::groupName("alpha", "metal"));

    if (mesh_.foundObject<volScalarField>(metalName))
    {
        const volScalarField alphaMetal
        (
            min(max(mesh_.lookupObject<volScalarField>(metalName), scalar(0)), scalar(1))
        );

        alphaMelted_ =
            min(alphaMetal, max(alphaMelted_, alphaMetal - alphaSolid));
    }
    else
    {
        alphaMelted_ = max(alphaMelted_, 1 - alphaSolid);
    }

    alphaMelted_.correctBoundaryConditions();

    return true;
}


bool Foam::functionObjects::meltedFraction::write()
{
    if (time_.writeTime())
    {
        alphaMelted_.write();
    }

    return true;
}


// ************************************************************************* //

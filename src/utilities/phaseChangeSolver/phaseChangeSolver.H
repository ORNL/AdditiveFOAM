/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2022 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
                Copyright (C) 2023-2026 Oak Ridge National Laboratory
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
    Foam::phaseChangeSolver

Description
    Phase-change iteration of the energy equation on a thermoPath: the latent
    heat is linearized in temperature with the ddt scheme of T, the energy
    equation is solved, and every cell is projected back onto the path at its
    enthalpy. The solid volume fraction is alpha*F(T), with alpha an optional
    material volume fraction.

    The solver supplies its sensible enthalpy per volume to project() through
    rhoHstar(celli, T0, Tstar), rhoH(celli, T) and rhoCp(celli, T).

Usage
    \verbatim
        phaseChangeSolver phaseChange(T, alphaSolid, path, rho*Lf, &alpha);

        phaseChange.begin(nCorrectors, tolerance);

        while (phaseChange.loop())
        {
            fvScalarMatrix TEqn
            (
                sensibleTerms == phaseChange.latentSource()
            );

            TEqn.solve();

            phaseChange.project(sensible);
        }
    \endverbatim

SourceFiles
    phaseChangeSolver.C
    phaseChangeSolverTemplates.C

\*---------------------------------------------------------------------------*/

#ifndef phaseChangeSolver_H
#define phaseChangeSolver_H

#include "volFields.H"
#include "fvMatrices.H"
#include "thermoPath.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class phaseChangeSolver Declaration
\*---------------------------------------------------------------------------*/

class phaseChangeSolver
{
    // Private Data

        const fvMesh& mesh_;

        //- Temperature
        volScalarField& T_;

        //- Solid volume fraction of the cell
        volScalarField& alphaSolid_;

        //- Phase-change path
        const thermoPath& path_;

        //- Latent heat per volume of the material
        const dimensionedScalar rhoLf_;

        //- Optional material volume fraction
        const volScalarField* alphaPtr_;

        //- Temperature of the linearization
        volScalarField T0_;

        //- Derivative of the solid fraction with temperature at T0
        volScalarField dFdT_;

        //- Solid fraction before the solve
        volScalarField alphaSolid0_;

        //- Maximum number of iterations
        label nCorr_;

        //- Tolerance on the solid fraction change
        scalar tol_;

        //- Iteration count
        label iter_;

        //- Largest solid fraction change of the last solve
        scalar residual_;

        bool converged_;


    // Private Member Functions

        //- Linearize the solid fraction about the current temperature
        void linearize();

        //- Volume fraction of the material in a cell
        inline scalar alpha(const label celli) const
        {
            return alphaPtr_ ? (*alphaPtr_)[celli] : 1;
        }

        //- Project one cell onto the path at enthalpy rhoHstar
        template<class SensibleEnergy>
        label solveCell
        (
            const label celli,
            const scalar rhoHstar,
            const scalar TLo,
            const scalar THi,
            const SensibleEnergy& sensible,
            scalar& TCell,
            scalar& alphaSolid
        ) const;


public:

    // Static Data

        //- Maximum iterations of the cell projection
        static const label maxCellIter = 60;


    // Constructors

        phaseChangeSolver
        (
            volScalarField& T,
            volScalarField& alphaSolid,
            const thermoPath& path,
            const dimensionedScalar& rhoLf,
            const volScalarField* alpha = nullptr
        );

        //- Disallow default bitwise copy construction
        phaseChangeSolver(const phaseChangeSolver&) = delete;


    // Member Functions

        //- Start the iteration of a time step
        void begin(const label nCorr, const scalar tol);

        //- Linearize for the next solve; false when converged or exhausted
        bool loop();

        //- Linearized latent heat source
        tmp<fvScalarMatrix> latentSource(const bool eulerDdt = false) const;

        //- Project every cell onto the path
        template<class SensibleEnergy>
        void project(const SensibleEnergy& sensible);

        //- Set T and the solid fraction from the enthalpy per volume
        template<class SensibleEnergy>
        void setFromEnthalpy
        (
            const volScalarField& rhoH,
            const SensibleEnergy& sensible
        );


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const phaseChangeSolver&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "phaseChangeSolverTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

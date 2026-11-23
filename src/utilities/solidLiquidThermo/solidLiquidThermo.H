/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
                Copyright (C) 2026 Oak Ridge National Laboratory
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
    Foam::solidLiquidThermo

Description
    Thermodynamics of the material from transportProperties: the phase-change
    path, density, thermal expansion, latent heat, optional vaporization
    constants, and the solid fraction, sensible enthalpy, heat capacity and
    conductivity of the solid-liquid mixture. Solid properties are evaluated
    between 300 K and the solidus, liquid properties between the liquidus and
    twice the liquidus. The sensible enthalpy is zero at the solidus.

\*---------------------------------------------------------------------------*/

#ifndef solidLiquidThermo_H
#define solidLiquidThermo_H

#include "thermoPath.H"
#include "Polynomial.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class solidLiquidThermo
{
    // Private Data

        //- Phase-change path
        thermoPath path_;

        dimensionedScalar rho_;
        dimensionedScalar beta_;
        dimensionedScalar Lf_;

        //- Vaporization constants, when given
        bool vaporization_;
        scalar Tvap_;
        scalar Lv_;
        scalar M_;
        scalar p0_;

        //- Path temperatures, ascending
        scalarField T_;

        //- Solid fraction at the path temperatures
        scalarField fs_;

        //- Integral of the solid fraction from the solidus
        scalarField Ifs_;

        Polynomial<3> CpS_;
        Polynomial<3> CpL_;
        Polynomial<3> kappaS_;
        Polynomial<3> kappaL_;

        scalar Ts_;
        scalar Tl_;

        //- Sensible enthalpy at the liquidus
        scalar hl_;


    // Private Member Functions

        //- Path segment containing T, solidus < T < liquidus
        label segment(const scalar T) const
        {
            label i = 0;
            while (i < T_.size() - 2 && T_[i + 1] < T)
            {
                i++;
            }
            return i;
        }

        //- Integral of the solid fraction from the solidus to T
        scalar integralFs(const scalar T) const
        {
            if (T <= Ts_)
            {
                return 0;
            }
            if (T >= Tl_)
            {
                return Ifs_.last();
            }
            const label i = segment(T);
            return Ifs_[i] + 0.5*(fs_[i] + fs(T))*(T - T_[i]);
        }


public:

    // Constructors

        solidLiquidThermo
        (
            const IOdictionary& transportProperties,
            const Time& runTime
        )
        :
            path_(transportProperties, runTime),
            rho_("rho", dimDensity, transportProperties.lookup("rho")),
            beta_
            (
                "beta",
                dimless/dimTemperature,
                transportProperties.lookup("beta")
            ),
            Lf_("Lf", dimEnergy/dimMass, transportProperties.lookup("Lf")),
            vaporization_(transportProperties.found("vaporization")),
            Tvap_(vGreat),
            Lv_(0),
            M_(0),
            p0_(101325),
            CpS_(transportProperties.subDict("solid").lookup("Cp")),
            CpL_(transportProperties.subDict("liquid").lookup("Cp")),
            kappaS_(transportProperties.subDict("solid").lookup("kappa")),
            kappaL_(transportProperties.subDict("liquid").lookup("kappa")),
            Ts_(path_.solidus()),
            Tl_(path_.liquidus())
        {
            if (vaporization_)
            {
                const dictionary& dict =
                    transportProperties.subDict("vaporization");

                Tvap_ = dict.lookup<scalar>("Tvap");
                Lv_ = dict.lookup<scalar>("Lv");
                M_ = dict.lookup<scalar>("M");
                p0_ = dict.lookupOrDefault<scalar>("p0", p0_);
            }

            T_ = path_.x();
            fs_ = path_.y();

            for (label i = 1; i < T_.size(); i++)
            {
                if
                (
                    T_[i] < T_[i - 1]
                 || fs_[i] > fs_[i - 1]
                 || (T_[i] == T_[i - 1] && fs_[i] == fs_[i - 1])
                )
                {
                    FatalErrorInFunction
                        << "thermoPath must have non-decreasing temperatures "
                        << "and non-increasing solid fractions"
                        << exit(FatalError);
                }
            }

            Ifs_.setSize(T_.size(), 0);
            for (label i = 1; i < T_.size(); i++)
            {
                Ifs_[i] =
                    Ifs_[i - 1] + 0.5*(fs_[i - 1] + fs_[i])*(T_[i] - T_[i - 1]);
            }

            hl_ =
                CpL_.value(Tl_)*(Tl_ - Ts_)
              + (CpS_.value(Ts_) - CpL_.value(Tl_))*Ifs_.last();
        }


    // Member Functions

        const thermoPath& path() const
        {
            return path_;
        }

        const dimensionedScalar& rho() const
        {
            return rho_;
        }

        const dimensionedScalar& beta() const
        {
            return beta_;
        }

        const dimensionedScalar& Lf() const
        {
            return Lf_;
        }

        //- True when vaporization constants are given
        bool vaporization() const
        {
            return vaporization_;
        }

        //- Boiling point [K], vGreat without vaporization
        scalar Tvap() const
        {
            return Tvap_;
        }

        //- Latent heat of vaporization [J/kg]
        scalar Lv() const
        {
            return Lv_;
        }

        //- Molar mass [kg/mol]
        scalar M() const
        {
            return M_;
        }

        //- Ambient pressure of the boiling point [Pa]
        scalar p0() const
        {
            return p0_;
        }

        scalar solidus() const
        {
            return Ts_;
        }

        scalar liquidus() const
        {
            return Tl_;
        }

        //- Equilibrium solid fraction
        scalar fs(const scalar T) const
        {
            if (T <= Ts_)
            {
                return 1;
            }
            if (T >= Tl_)
            {
                return 0;
            }
            const label i = segment(T);
            return
                fs_[i]
              + (fs_[i + 1] - fs_[i])*(T - T_[i])/(T_[i + 1] - T_[i]);
        }

        //- Specific heat capacity at T and solid fraction f
        scalar Cp(const scalar T, const scalar f) const
        {
            if (T <= Ts_ && f >= 1)
            {
                return CpS_.value(max(T, 300.0));
            }
            if (T >= Tl_ && f <= 0)
            {
                return CpL_.value(min(T, 2*Tl_));
            }
            return f*CpS_.value(Ts_) + (1 - f)*CpL_.value(Tl_);
        }

        //- Specific heat capacity on the path
        scalar Cp(const scalar T) const
        {
            return Cp(T, fs(T));
        }

        //- Sensible enthalpy relative to the solidus
        scalar h(const scalar T) const
        {
            if (T <= Ts_)
            {
                return
                    T >= 300
                  ? CpS_.integral(Ts_, T)
                  : CpS_.integral(Ts_, 300) + CpS_.value(300)*(T - 300);
            }
            if (T >= Tl_)
            {
                return
                    hl_
                  + (
                        T <= 2*Tl_
                      ? CpL_.integral(Tl_, T)
                      : CpL_.integral(Tl_, 2*Tl_)
                      + CpL_.value(2*Tl_)*(T - 2*Tl_)
                    );
            }
            return
                CpL_.value(Tl_)*(T - Ts_)
              + (CpS_.value(Ts_) - CpL_.value(Tl_))*integralFs(T);
        }

        //- Thermal conductivity at T and solid fraction f
        scalar kappa(const scalar T, const scalar f) const
        {
            return
                f*kappaS_.value(min(max(T, 300.0), Ts_))
              + (1 - f)*kappaL_.value(min(max(T, Tl_), 2*Tl_));
        }

        //- Thermal conductivity on the path
        scalar kappa(const scalar T) const
        {
            return kappa(T, fs(T));
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

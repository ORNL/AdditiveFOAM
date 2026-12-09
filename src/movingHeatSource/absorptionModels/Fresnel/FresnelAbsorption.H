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
    Foam::absorptionModels::Fresnel

Description
    Fresnel absorptivity of a metal surface with complex refractive index
    n + ik for unpolarized light at the local incidence angle, and the
    reflection coefficients of the s and p polarizations. n and k are read
    from the absorption dictionary or from the optical sub-dictionary of
    transportProperties.

SourceFiles
    FresnelAbsorption.C

\*---------------------------------------------------------------------------*/

#ifndef FresnelAbsorption_H
#define FresnelAbsorption_H

#include "absorptionModel.H"

namespace Foam
{
namespace absorptionModels
{

class Fresnel
:
    public absorptionModel
{
    //- Real and imaginary parts of the refractive index
    scalar n_;
    scalar k_;

public:

    TypeName("Fresnel");

    Fresnel(const dictionary& dict, const fvMesh& mesh);

    virtual ~Fresnel()
    {}

    //- Normal-incidence absorptivity
    virtual scalar eta(const scalar aspectRatio) const
    {
        return eta(aspectRatio, 1.0);
    }

    //- Absorptivity at the incidence cosine cosTheta
    virtual scalar eta(const scalar aspectRatio, const scalar cosTheta) const;

    //- Reflection coefficients of the s and p polarizations at the
    //  incidence cosine cosTheta
    virtual bool reflection
    (
        const scalar cosTheta,
        std::complex<scalar>& rs,
        std::complex<scalar>& rp
    ) const;

    virtual word scope() const
    {
        return "surface";
    }
};

}
}

#endif

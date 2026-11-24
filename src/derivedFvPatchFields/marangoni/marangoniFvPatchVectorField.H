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
    marangoniFvPatchVectorField

Description
    This boundary condition applies a Marangoni velocity condition. The
    surface-tension temperature coefficient dSigmadT can be specified on the
    boundary condition; otherwise it is the slope of the sigma Function1 of
    temperature in constant/transportProperties at the patch temperature.

SourceFiles
    marangoniFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef marangoniFvPatchVectorField_H
#define marangoniFvPatchVectorField_H

#include "fvPatchFields.H"
#include "transformFvPatchFields.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class marangoniFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class marangoniFvPatchVectorField
:
    public transformFvPatchVectorField
{
    // Private Data

        //- slope of surface tension w.r.t. temperature
        scalar dSigmadT_;

        //- Surface tension as a function of temperature, used when dSigmadT
        //  is not specified
        autoPtr<Function1<scalar>> sigma_;

        //- maximum temperature used in surface tension calculation (optional)
        scalar Tmax_;

public:

    //- Runtime type information
    TypeName("marangoni");


    // Constructors

        //- Construct from patch and internal field
        marangoniFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, fvMesh>&
        );

        //- Construct from patch, internal field and dictionary
        marangoniFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given mixedTypeFvPatchField
        //  onto a new patch
        marangoniFvPatchVectorField
        (
            const marangoniFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        marangoniFvPatchVectorField
        (
            const marangoniFvPatchVectorField&
        ) = delete;

        //- Copy constructor setting internal field reference
        marangoniFvPatchVectorField
        (
            const marangoniFvPatchVectorField&,
            const DimensionedField<vector, fvMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, fvMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new marangoniFvPatchVectorField(*this, iF)
            );
        }


    // Member Functions

        // Mapping functions

            //- Map the given fvPatchField onto this fvPatchField
            virtual void map
            (
                const fvPatchVectorField&,
                const fieldMapper&
            );

            //- Reset the fvPatchField to the given fvPatchField
            //  Used for mesh to mesh mapping
            virtual void reset(const fvPatchVectorField&);


        // Evaluation functions

            //- Return false: the patch value is not altered by assignment, so
            //  the boundary flux is that of the tangential patch value
            virtual bool assignable() const
            {
                return false;
            }

            //- Return gradient at boundary
            virtual tmp<vectorField> snGrad() const;

            //- Evaluate the patch field
            virtual void evaluate
            (
                const Pstream::commsTypes commsType =
                    Pstream::commsTypes::blocking
            );

            //- Return face-gradient transform diagonal
            virtual tmp<vectorField> snGradTransformDiag() const;

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#endif

// ************************************************************************* //

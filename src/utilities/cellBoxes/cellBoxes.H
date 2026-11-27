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
    Foam::cellBoxes

Description
    Bounding boxes of the cells, the cells that are hexahedra and the vertical
    columns of cells, which share the horizontal position of their centers
    and are numbered over all processors. Deleted when the mesh changes and
    rebuilt on the next request.

SourceFiles
    cellBoxes.C

\*---------------------------------------------------------------------------*/

#ifndef cellBoxes_H
#define cellBoxes_H

#include "DemandDrivenMeshObject.H"
#include "fvMesh.H"
#include "PackedBoolList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class cellBoxes Declaration
\*---------------------------------------------------------------------------*/

class cellBoxes
:
    public DemandDrivenMeshObject
    <
        fvMesh,
        DeletableMeshObject,
        cellBoxes
    >
{
    // Private Data

        //- Lower and upper corner of each cell
        pointField min_;

        pointField max_;

        //- Cells that are hexahedra
        mutable autoPtr<PackedBoolList> hexPtr_;

        //- Column of each cell
        mutable autoPtr<labelList> columnPtr_;

        mutable label nColumns_;


    // Private Member Functions

        void calcHex() const;

        void calcColumns() const;


protected:

    friend class DemandDrivenMeshObject
    <
        fvMesh,
        DeletableMeshObject,
        cellBoxes
    >;

    // Protected Constructors

        //- Construct from mesh
        explicit cellBoxes(const fvMesh& mesh);


public:

    // Declare name of the class and its debug switch
    ClassName("cellBoxes");


    // Constructors

        //- Disallow default bitwise copy construction
        cellBoxes(const cellBoxes&) = delete;


    //- Destructor
    virtual ~cellBoxes();


    // Member Functions

        const pointField& min() const
        {
            return min_;
        }

        const pointField& max() const
        {
            return max_;
        }

        vector span(const label celli) const
        {
            return max_[celli] - min_[celli];
        }

        const PackedBoolList& hex() const
        {
            if (!hexPtr_.valid())
            {
                calcHex();
            }

            return hexPtr_();
        }

        const labelList& column() const
        {
            if (!columnPtr_.valid())
            {
                calcColumns();
            }

            return columnPtr_();
        }

        label nColumns() const
        {
            column();

            return nColumns_;
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const cellBoxes&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

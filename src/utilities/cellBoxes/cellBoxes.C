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

#include "cellBoxes.H"
#include "hexMatcher.H"
#include "HashTable.H"
#include "labelPair.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cellBoxes, 0);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::cellBoxes::calcHex() const
{
    const fvMesh& mesh = this->mesh();

    hexPtr_.set(new PackedBoolList(mesh.nCells()));
    PackedBoolList& hex = hexPtr_();

    hexMatcher matcher;

    forAll(hex, celli)
    {
        hex[celli] = matcher.isA(mesh, celli);
    }
}


void Foam::cellBoxes::calcColumns() const
{
    const vectorField& C = mesh().cellCentres();

    // Columns are identified by their cell-center (x, y) on a 1 nm grid
    auto key = [&](const label celli)
    {
        return labelPair(round(C[celli].x()*1e9), round(C[celli].y()*1e9));
    };

    typedef HashTable<label, labelPair, labelPair::Hash<>> columnTable;

    columnTable index;

    forAll(C, celli)
    {
        index.insert(key(celli), 0);
    }

    // Number the columns over all processors
    Pstream::mapCombineGather(index, maxEqOp<label>());

    if (Pstream::master())
    {
        label columni = 0;
        forAllIter(columnTable, index, iter)
        {
            iter() = columni++;
        }
    }

    Pstream::mapCombineScatter(index);

    nColumns_ = index.size();

    columnPtr_.set(new labelList(C.size()));
    labelList& column = columnPtr_();

    forAll(column, celli)
    {
        column[celli] = index[key(celli)];
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cellBoxes::cellBoxes(const fvMesh& mesh)
:
    DemandDrivenMeshObject
    <
        fvMesh,
        DeletableMeshObject,
        cellBoxes
    >(mesh),
    min_(mesh.nCells()),
    max_(mesh.nCells()),
    nColumns_(0)
{
    const pointField& points = mesh.points();
    const faceList& faces = mesh.faces();
    const cellList& cells = mesh.cells();

    forAll(cells, celli)
    {
        point lo(point::max), hi(point::min);

        const cell& c = cells[celli];
        forAll(c, i)
        {
            const face& f = faces[c[i]];
            forAll(f, j)
            {
                lo = Foam::min(lo, points[f[j]]);
                hi = Foam::max(hi, points[f[j]]);
            }
        }

        min_[celli] = lo;
        max_[celli] = hi;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::cellBoxes::~cellBoxes()
{}


// ************************************************************************* //

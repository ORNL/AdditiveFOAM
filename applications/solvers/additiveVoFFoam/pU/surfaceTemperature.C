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
#include "surfaceTemperature.H"
#include "fvcAverage.H"
#include "fvcGrad.H"
#include "cellBoxes.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::surfaceTemperature::surfaceTemperature
(
    const volScalarField& alpha1,
    const volScalarField& alpha1c,
    const volScalarField& T
)
:
    T_(T),
    interfaceCells_(T.mesh().nCells()),
    Ts_(T.primitiveField())
{
    // Less metal counts as gas, more as a full cell
    const scalar alphaMix = 0.05;
    const scalar alphaHi = 1e-3;

    // A neighbor with less metal does not count in the limiter
    const scalar alphaRef = 0.01;

    // Filter of the least squares where a direction is poorly spanned
    const scalar filter = 1e-2;

    const fvMesh& mesh = T.mesh();
    const cellBoxes& boxes = cellBoxes::New(mesh);

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const vectorField& C = mesh.C();

    // Interface normal from the smoothed metal fraction
    volScalarField alpha1a("alpha1a", alpha1);
    for (label i = 0; i < 3; i++)
    {
        alpha1a = 0.5*fvc::average(alpha1a) + 0.5*alpha1a;
        alpha1a.correctBoundaryConditions();
    }
    const volVectorField gradAlpha(fvc::grad(alpha1a, "nHat"));

    // A full cell beside a cell that counts as gas carries the interface
    PackedBoolList besideGas(mesh.nCells());
    forAll(neighbour, facei)
    {
        if (alpha1c[neighbour[facei]] <= alphaMix)
        {
            besideGas.set(owner[facei]);
        }
        if (alpha1c[owner[facei]] <= alphaMix)
        {
            besideGas.set(neighbour[facei]);
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& ap = alpha1c.boundaryField()[patchi];

        if (ap.coupled())
        {
            const scalarField an(ap.patchNeighbourField());
            const labelUList& cells = mesh.boundary()[patchi].faceCells();

            forAll(cells, i)
            {
                if (an[i] <= alphaMix)
                {
                    besideGas.set(cells[i]);
                }
            }
        }
    }

    // Plane that cuts each interface cell at its metal fraction: mean depth
    // of the metal below it and offset of the metal centroid from the cell
    // center
    vectorField nHat(mesh.nCells(), Zero);
    scalarField depth(mesh.nCells(), 0);
    volVectorField metalOffset
    (
        volVectorField::New
        (
            "metalOffset",
            mesh,
            dimensionedVector(dimLength, Zero)
        )
    );
    vectorField& offset = metalOffset.primitiveFieldRef();

    auto pw = [](const scalar x, const label k)
    {
        return x > 0 ? (k == 3 ? x*x*x : x*x*x*x) : scalar(0);
    };

    forAll(depth, celli)
    {
        const scalar a = alpha1c[celli];
        const scalar magG = mag(gradAlpha[celli]);

        if
        (
            a > alphaMix
         && magG > vSmall
         && (a < 1 - alphaHi || besideGas.get(celli))
        )
        {
            interfaceCells_.set(celli);
            nHat[celli] = gradAlpha[celli]/magG;

            const vector& n = nHat[celli];
            const vector D(boxes.span(celli));

            scalar m[3];
            scalar mMax = 0;
            for (direction i = 0; i < 3; i++)
            {
                m[i] = mag(n[i])*D[i];
                mMax = max(mMax, m[i]);
            }
            for (direction i = 0; i < 3; i++)
            {
                m[i] = max(m[i], 1e-4*mMax);
            }
            const scalar S = m[0] + m[1] + m[2];
            const scalar V6 = 6*m[0]*m[1]*m[2];

            auto P = [&](const scalar al, const label k)
            {
                return
                    pw(al, k)
                  - pw(al - m[0], k) - pw(al - m[1], k) - pw(al - m[2], k)
                  + pw(al - m[0] - m[1], k) + pw(al - m[0] - m[2], k)
                  + pw(al - m[1] - m[2], k)
                  - pw(al - S, k);
            };

            scalar lo = 0;
            scalar hi = S;
            for (label iter = 0; iter < 60; iter++)
            {
                const scalar al = 0.5*(lo + hi);

                if (P(al, 3) < a*V6)
                {
                    lo = al;
                }
                else
                {
                    hi = al;
                }
            }
            const scalar al = 0.5*(lo + hi);
            const scalar p3 = P(al, 3);
            const scalar p4 = P(al, 4);

            depth[celli] = p4/(4*p3);

            for (direction i = 0; i < 3; i++)
            {
                const direction j = (i + 1) % 3;
                const direction k = (i + 2) % 3;

                const scalar q =
                  - pw(al - m[i], 3)
                  + pw(al - m[i] - m[j], 3) + pw(al - m[i] - m[k], 3)
                  - pw(al - S, 3);

                offset[celli][i] =
                    (n[i] >= 0 ? 1 : -1)*D[i]
                   *(0.5 - (4*q + p4/m[i])/(4*p3));
            }
        }
    }
    metalOffset.correctBoundaryConditions();

    // Temperature gradient of the metal by least squares over the face
    // neighbors, with the samples at the metal centroids
    vectorField gradT(mesh.nCells(), Zero);
    scalarField dTMax(mesh.nCells(), 0);
    {
        symmTensorField G(mesh.nCells(), Zero);
        vectorField b(mesh.nCells(), Zero);

        auto add = [&]
        (
            const label celli,
            const scalar w,
            const vector& d,
            const scalar dT
        )
        {
            G[celli] += w*sqr(d)/magSqr(d);
            b[celli] += w*dT*d/magSqr(d);

            if (w > alphaRef)
            {
                dTMax[celli] = max(dTMax[celli], mag(dT));
            }
        };

        forAll(neighbour, facei)
        {
            const label own = owner[facei];
            const label nei = neighbour[facei];

            if (!interfaceCells_[own] && !interfaceCells_[nei])
            {
                continue;
            }

            const vector d(C[nei] + offset[nei] - C[own] - offset[own]);

            if (interfaceCells_[own])
            {
                add(own, alpha1c[nei], d, T[nei] - T[own]);
            }
            if (interfaceCells_[nei])
            {
                add(nei, alpha1c[own], -d, T[own] - T[nei]);
            }
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatchScalarField& ap = alpha1c.boundaryField()[patchi];
            const fvPatchScalarField& Tp = T.boundaryField()[patchi];
            const fvPatchVectorField& op =
                metalOffset.boundaryField()[patchi];

            const scalarField an(ap.coupled() ? ap.patchNeighbourField() : ap);
            const scalarField Tn(Tp.coupled() ? Tp.patchNeighbourField() : Tp);
            const vectorField on(op.coupled() ? op.patchNeighbourField() : op);

            const labelUList& cells = mesh.boundary()[patchi].faceCells();
            const vectorField d(mesh.boundary()[patchi].delta());

            forAll(cells, i)
            {
                const label celli = cells[i];

                if (interfaceCells_[celli])
                {
                    add
                    (
                        celli,
                        an[i],
                        d[i] + on[i] - offset[celli],
                        Tn[i] - T[celli]
                    );
                }
            }
        }

        forAll(G, celli)
        {
            const scalar trG = tr(G[celli]);

            if (interfaceCells_[celli] && trG > vSmall)
            {
                const symmTensor Gs(G[celli]/trG);

                gradT[celli] =
                    inv((Gs & Gs) + sqr(filter)*tensor::I)
                  & (Gs & (b[celli]/trG));
            }
        }
    }

    forAll(Ts_, celli)
    {
        if (interfaceCells_[celli])
        {
            const scalar dT =
                max
                (
                    min
                    (
                        depth[celli]*(nHat[celli] & gradT[celli]),
                        dTMax[celli]
                    ),
                    -dTMax[celli]
                );

            Ts_[celli] = T[celli] - dT;
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::surfaceTemperature::T
(
    const volScalarField& alphaLiquid
) const
{
    const fvMesh& mesh = T_.mesh();

    tmp<volScalarField> tTs
    (
        volScalarField::New("Ts", mesh, dimensionedScalar(dimTemperature, 0))
    );
    volScalarField& Ts = tTs.ref();

    Ts.primitiveFieldRef() = Ts_;
    forAll(Ts.boundaryField(), patchi)
    {
        Ts.boundaryFieldRef()[patchi] = T_.boundaryField()[patchi];
    }

    volScalarField TsWeight
    (
        volScalarField::New("TsWeight", mesh, dimensionedScalar(dimless, 0))
    );
    scalarField& w = TsWeight.primitiveFieldRef();

    forAll(w, celli)
    {
        if (interfaceCells_[celli])
        {
            w[celli] = alphaLiquid[celli];
        }
    }

    Ts.correctBoundaryConditions();
    TsWeight.correctBoundaryConditions();

    // Differences from the cell's own temperature keep a uniform field exact
    scalarField num(mesh.nCells(), 0);
    scalarField den(mesh.nCells(), 0);

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();

    forAll(neighbour, facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];

        num[own] += w[nei]*(Ts[nei] - T_[own]);
        den[own] += w[nei];

        num[nei] += w[own]*(Ts[own] - T_[nei]);
        den[nei] += w[own];
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& wp = TsWeight.boundaryField()[patchi];

        if (wp.coupled())
        {
            const scalarField wn(wp.patchNeighbourField());
            const scalarField Tn
            (
                Ts.boundaryField()[patchi].patchNeighbourField()
            );
            const labelUList& cells = mesh.boundary()[patchi].faceCells();

            forAll(cells, i)
            {
                num[cells[i]] += wn[i]*(Tn[i] - T_[cells[i]]);
                den[cells[i]] += wn[i];
            }
        }
    }

    forAll(den, celli)
    {
        if (!interfaceCells_[celli] && alphaLiquid[celli] > 0 && den[celli] > 0)
        {
            Ts[celli] = T_[celli] + num[celli]/den[celli];
        }
    }

    Ts.correctBoundaryConditions();

    return tTs;
}


// ************************************************************************* //

surfaceScalarField surfaceTensionForce
(
    IOobject("surfaceTensionForce", runTime.name(), mesh),
    mesh,
    dimensionedScalar(dimForce/dimVolume, 0)
);

{
    // Smoothed metal fraction for the interface normal
    volScalarField alpha1a("alpha1a", alpha1);
    for (label i = 0; i < 3; i++)
    {
        alpha1a = 0.5*fvc::average(alpha1a) + 0.5*alpha1a;
        alpha1a.correctBoundaryConditions();
    }
    const surfaceVectorField gradAlphaf
    (
        fvc::interpolate(fvc::grad(alpha1a, "nHat"))
    );

    const surfaceVectorField nHatf(gradAlphaf/(mag(gradAlphaf) + deltaN));

    // Curvature, smoothed toward the interface
    const volScalarField K(-fvc::div(nHatf & mesh.Sf()));

    const volScalarField w(sqrt(alpha1c*(1.0 - alpha1c) + 0.001));
    const volScalarField wInterface(2.0*sqrt(alpha1c*(1.0 - alpha1c)));

    const volScalarField wAverage(fvc::average(w));

    auto smooth = [&](const volScalarField& K)
    {
        volScalarField Ks
        (
            wInterface*K
          + (1.0 - wInterface)*fvc::average(w*K)/wAverage
        );
        Ks.correctBoundaryConditions();
        return Ks;
    };

    const volScalarField Ks(smooth(smooth(K)));

    surfaceScalarField Kf(fvc::interpolate(w*Ks)/fvc::interpolate(w));

    const volVectorField gradAlpha1(fvc::grad(alpha1c));

    if (curvature == "heightFunction")
    {
        volScalarField Khf("Khf", Ks);
        volScalarField band
        (
            volScalarField::New("band", mesh, dimensionedScalar(dimless, 0))
        );

        heightFunction.curvature
        (
            alpha1c,
            gradAlpha1/(mag(gradAlpha1) + deltaN),
            Ks,
            Khf,
            band
        );

        // Faces take the interface-weighted mean of their band cells
        Kf =
            fvc::interpolate(band*w*Khf)
           /max(fvc::interpolate(band*w), dimensionedScalar(dimless, small));
    }

    const volScalarField alphaLiquid(max(alpha1c - alphaSolid, scalar(0)));

    // Temperature at the metal surface
    const surfaceTemperature surfaceT(alpha1, alpha1c, T);
    const volScalarField Ts(surfaceT.T(alphaLiquid));

    // Surface tension of the liquid, from the solidus up
    const volScalarField Tsigma(max(Ts, solidus));

    volScalarField sigma
    (
        volScalarField::New("sigma", mesh, dimForce/dimLength)
    );
    sigma.primitiveFieldRef() = sigmaFunction->value(Tsigma.primitiveField());
    forAll(sigma.boundaryField(), patchi)
    {
        sigma.boundaryFieldRef()[patchi] =
            sigmaFunction->value(Tsigma.boundaryField()[patchi]);
    }

    const volScalarField alpha2c(1.0 - alpha1c);

    // Surface properties are taken from the liquid side of the face
    const surfaceScalarField alphaLiquidf(fvc::interpolate(alphaLiquid));

    auto liquidFace = [&](const auto& field)
    {
        return fvc::interpolate(alphaLiquid*field)/max(alphaLiquidf, small);
    };

    // Surface pressure: capillary and recoil
    surfaceScalarField pSurfacef(liquidFace(sigma)*Kf);

    if (recoil)
    {
        const volScalarField pRecoil
        (
            dimensionedScalar(dimPressure, pRecoil0)
           *exp
            (
                dimensionedScalar(dimTemperature, TvapTheta)
               *(
                    1.0/dimensionedScalar(dimTemperature, Tvap)
                  - 1.0/max(Ts, dimensionedScalar(dimTemperature, 1))
                )
            )
        );

        pSurfacef += liquidFace(pRecoil);
    }

    surfaceTensionForce +=
        pSurfacef
       *(
            fvc::interpolate(alpha2c)*fvc::snGrad(alphaLiquid)
          - fvc::interpolate(alphaLiquid)*fvc::snGrad(alpha2c)
        );

    // Gradient of sigma along the surface
    volVectorField gradSigma
    (
        volVectorField::New
        (
            "gradSigma",
            mesh,
            dimensionedVector(sigma.dimensions()/dimLength, Zero),
            extrapolatedCalculatedFvPatchField<vector>::typeName
        )
    );
    {
        // A cell with less metal holds no value
        const scalar alphaLo = 1e-3;

        // Lower bound of the metal fraction in the liquid share of a cell
        const scalar alphaRef = 0.01;

        // Filter of the least squares where a direction is poorly spanned
        const scalar filter = 1e-2;

        const PackedBoolList& interfaceCells = surfaceT.interfaceCells();

        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const vectorField& C = mesh.C();

        // Sigma at the surface temperature, weighted by the liquid fraction,
        // which keeps out thin cells whose temperature the gas has diluted
        volScalarField sigmaS
        (
            volScalarField::New
            (
                "sigmaS",
                mesh,
                dimensionedScalar(sigma.dimensions(), 0)
            )
        );
        volScalarField sigmaSw
        (
            volScalarField::New("sigmaSw", mesh, dimensionedScalar(dimless, 0))
        );
        volVectorField sigmaSPos
        (
            volVectorField::New
            (
                "sigmaSPos",
                mesh,
                dimensionedVector(dimLength, Zero)
            )
        );
        scalarField& sS = sigmaS.primitiveFieldRef();
        scalarField& sW = sigmaSw.primitiveFieldRef();
        vectorField& sP = sigmaSPos.primitiveFieldRef();

        forAll(sS, celli)
        {
            if (interfaceCells[celli])
            {
                sS[celli] =
                    sigmaFunction->value(max(Ts[celli], solidus.value()));
                sW[celli] = alphaLiquid[celli];
            }
        }

        // Cells without a value that hold liquid, or gas, take the weighted
        // mean of their face neighbors. The value stands at the weighted mean
        // position of its sources
        {
            sigmaS.correctBoundaryConditions();
            sigmaSw.correctBoundaryConditions();

            scalarField num(mesh.nCells(), 0);
            scalarField den(mesh.nCells(), 0);
            vectorField nPos(mesh.nCells(), Zero);

            forAll(neighbour, facei)
            {
                const label own = owner[facei];
                const label nei = neighbour[facei];
                const vector d(C[nei] - C[own]);

                num[own] += sW[nei]*sS[nei];
                den[own] += sW[nei];
                nPos[own] += sW[nei]*d;

                num[nei] += sW[own]*sS[own];
                den[nei] += sW[own];
                nPos[nei] -= sW[own]*d;
            }

            forAll(mesh.boundary(), patchi)
            {
                const fvPatchScalarField& wp = sigmaSw.boundaryField()[patchi];

                if (wp.coupled())
                {
                    const scalarField wn(wp.patchNeighbourField());
                    const scalarField sn
                    (
                        sigmaS.boundaryField()[patchi].patchNeighbourField()
                    );
                    const labelUList& cells =
                        mesh.boundary()[patchi].faceCells();
                    const vectorField d(mesh.boundary()[patchi].delta());

                    forAll(cells, i)
                    {
                        num[cells[i]] += wn[i]*sn[i];
                        den[cells[i]] += wn[i];
                        nPos[cells[i]] += wn[i]*d[i];
                    }
                }
            }

            forAll(num, celli)
            {
                const scalar share =
                    alpha1c[celli] >= alphaLo
                  ? alphaLiquid[celli]/max(alpha1c[celli], alphaRef)
                  : scalar(1);

                if (!interfaceCells[celli] && share > 0 && den[celli] > 0)
                {
                    sS[celli] = num[celli]/den[celli];
                    sW[celli] = share*min(scalar(1), den[celli]);
                    sP[celli] = nPos[celli]/den[celli];
                }
            }
        }
        sigmaS.correctBoundaryConditions();
        sigmaSw.correctBoundaryConditions();
        sigmaSPos.correctBoundaryConditions();

        // Gradient of sigma in the interface cells by least squares over the
        // face neighbors
        volScalarField gradSigmaW
        (
            volScalarField::New
            (
                "gradSigmaW",
                mesh,
                dimensionedScalar(dimless, 0)
            )
        );
        scalarField& gW = gradSigmaW.primitiveFieldRef();
        vectorField& gS = gradSigma.primitiveFieldRef();
        {
            symmTensorField G(mesh.nCells(), Zero);
            vectorField b(mesh.nCells(), Zero);
            scalarField s(mesh.nCells(), 0);

            auto add = [&]
            (
                const label celli,
                const scalar w,
                const vector& d,
                const scalar magSqrD0,
                const scalar dSigma
            )
            {
                G[celli] += w*sqr(d);
                b[celli] += w*dSigma*d;
                s[celli] += w*magSqrD0;
            };

            forAll(neighbour, facei)
            {
                const label own = owner[facei];
                const label nei = neighbour[facei];

                if (!interfaceCells[own] && !interfaceCells[nei])
                {
                    continue;
                }

                const vector d0(C[nei] - C[own]);

                if (interfaceCells[own])
                {
                    add
                    (
                        own,
                        sW[nei],
                        d0 + sP[nei],
                        magSqr(d0),
                        sS[nei] - sS[own]
                    );
                }
                if (interfaceCells[nei])
                {
                    add
                    (
                        nei,
                        sW[own],
                        sP[own] - d0,
                        magSqr(d0),
                        sS[own] - sS[nei]
                    );
                }
            }

            forAll(mesh.boundary(), patchi)
            {
                const fvPatchScalarField& wp = sigmaSw.boundaryField()[patchi];

                if (wp.coupled())
                {
                    const scalarField wn(wp.patchNeighbourField());
                    const scalarField sn
                    (
                        sigmaS.boundaryField()[patchi].patchNeighbourField()
                    );
                    const vectorField pn
                    (
                        sigmaSPos.boundaryField()[patchi].patchNeighbourField()
                    );
                    const labelUList& cells =
                        mesh.boundary()[patchi].faceCells();
                    const vectorField d0(mesh.boundary()[patchi].delta());

                    forAll(cells, i)
                    {
                        const label celli = cells[i];

                        if (interfaceCells[celli])
                        {
                            add
                            (
                                celli,
                                wn[i],
                                d0[i] + pn[i],
                                magSqr(d0[i]),
                                sn[i] - sS[celli]
                            );
                        }
                    }
                }
            }

            forAll(G, celli)
            {
                if (interfaceCells[celli] && sW[celli] > 0 && s[celli] > vSmall)
                {
                    const symmTensor Gs(G[celli]/s[celli]);
                    const vector bs(b[celli]/s[celli]);

                    gS[celli] =
                        inv((Gs & Gs) + sqr(filter)*tensor::I) & (Gs & bs);
                    gW[celli] = sW[celli];
                }
            }
        }

        // Cells below that hold liquid take the weighted mean gradient of
        // their face neighbors, twice. Each sweep reads the state at its start
        for (label sweep = 0; sweep < 2; sweep++)
        {
            gradSigma.correctBoundaryConditions();
            gradSigmaW.correctBoundaryConditions();

            vectorField num(mesh.nCells(), Zero);
            scalarField den(mesh.nCells(), 0);

            forAll(neighbour, facei)
            {
                const label own = owner[facei];
                const label nei = neighbour[facei];

                num[own] += gW[nei]*gS[nei];
                den[own] += gW[nei];
                num[nei] += gW[own]*gS[own];
                den[nei] += gW[own];
            }

            forAll(mesh.boundary(), patchi)
            {
                const fvPatchScalarField& wp =
                    gradSigmaW.boundaryField()[patchi];

                if (wp.coupled())
                {
                    const scalarField wn(wp.patchNeighbourField());
                    const vectorField gn
                    (
                        gradSigma.boundaryField()[patchi].patchNeighbourField()
                    );
                    const labelUList& cells =
                        mesh.boundary()[patchi].faceCells();

                    forAll(cells, i)
                    {
                        num[cells[i]] += wn[i]*gn[i];
                        den[cells[i]] += wn[i];
                    }
                }
            }

            forAll(den, celli)
            {
                if
                (
                    gW[celli] == 0
                 && !interfaceCells[celli]
                 && alpha1c[celli] >= alphaLo
                 && alphaLiquid[celli] > 0
                 && den[celli] > 0
                )
                {
                    gS[celli] = num[celli]/den[celli];
                    gW[celli] = min(scalar(1), den[celli]);
                }
            }
        }

        gradSigma.correctBoundaryConditions();
    }

    // Marangoni stress, weighted by the liquid fraction as the surface
    // pressure
    const surfaceVectorField gradSigmaf(liquidFace(gradSigma));

    surfaceTensionForce +=
        (
            (gradSigmaf - (gradSigmaf & nHatf)*nHatf) & mesh.Sf()/mesh.magSf()
        )
       *alphaLiquidf*2*mag(fvc::interpolate(gradAlpha1));
}

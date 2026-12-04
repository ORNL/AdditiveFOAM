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

    // Surface tension of the liquid, from the solidus up
    const volScalarField Tsigma(max(T, solidus));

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

    const volScalarField alphaLiquid(max(alpha1c - alphaSolid, scalar(0)));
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
                  - 1.0/max(T, dimensionedScalar(dimTemperature, 1))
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

    // Gradient of sigma by least squares over the neighbors that hold liquid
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
        symmTensorField G(mesh.nCells(), Zero);
        vectorField b(mesh.nCells(), Zero);

        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const vectorField& C = mesh.C();

        forAll(neighbour, facei)
        {
            const label own = owner[facei];
            const label nei = neighbour[facei];

            const vector d(C[nei] - C[own]);
            const symmTensor dd(sqr(d)/magSqr(d));
            const vector dSigma((sigma[nei] - sigma[own])*d/magSqr(d));

            G[own] += alphaLiquid[nei]*dd;
            b[own] += alphaLiquid[nei]*dSigma;

            G[nei] += alphaLiquid[own]*dd;
            b[nei] += alphaLiquid[own]*dSigma;
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatchScalarField& ap = alphaLiquid.boundaryField()[patchi];
            const fvPatchScalarField& sp = sigma.boundaryField()[patchi];

            const scalarField an(ap.coupled() ? ap.patchNeighbourField() : ap);
            const scalarField sn(sp.coupled() ? sp.patchNeighbourField() : sp);

            const labelUList& cells = mesh.boundary()[patchi].faceCells();
            const vectorField d(mesh.boundary()[patchi].delta());

            forAll(cells, i)
            {
                const label celli = cells[i];

                G[celli] += an[i]*sqr(d[i])/magSqr(d[i]);
                b[celli] += an[i]*(sn[i] - sigma[celli])*d[i]/magSqr(d[i]);
            }
        }

        // A direction without liquid neighbors has no gradient
        forAll(G, celli)
        {
            const scalar trG = tr(G[celli]);

            if (trG > vSmall)
            {
                gradSigma[celli] =
                    inv(G[celli]/trG + 1e-10*symmTensor::I) & (b[celli]/trG);
            }
        }

        gradSigma.correctBoundaryConditions();
    }

    // Marangoni stress
    const surfaceVectorField gradSigmaf(liquidFace(gradSigma));

    surfaceTensionForce +=
        (
            (gradSigmaf - (gradSigmaf & nHatf)*nHatf) & mesh.Sf()/mesh.magSf()
        )
       *fvc::interpolate(alpha1c)*2*mag(fvc::interpolate(gradAlpha1));
}

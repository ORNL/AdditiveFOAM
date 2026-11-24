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
    const volScalarField alpha2a(1 - alpha1a);

    const surfaceVectorField gradAlphaf
    (
        fvc::interpolate(alpha2a)*fvc::interpolate(fvc::grad(alpha1a, "nHat"))
      - fvc::interpolate(alpha1a)*fvc::interpolate(fvc::grad(alpha2a, "nHat"))
    );

    const surfaceVectorField nHatf(gradAlphaf/(mag(gradAlphaf) + deltaN));

    // Curvature, smoothed toward the interface
    const volScalarField K(-fvc::div(nHatf & mesh.Sf()));

    const volScalarField w(sqrt(alpha1c*(1.0 - alpha1c) + 0.001));
    const volScalarField wInterface(2.0*sqrt(alpha1c*(1.0 - alpha1c)));

    auto smooth = [&](const volScalarField& K)
    {
        volScalarField Ks
        (
            wInterface*K
          + (1.0 - wInterface)*fvc::average(w*K)/fvc::average(w)
        );
        Ks.correctBoundaryConditions();
        return Ks;
    };

    const volScalarField Ks(smooth(smooth(K)));

    surfaceScalarField Kf(fvc::interpolate(w*Ks)/fvc::interpolate(w));

    if (curvature == "heightFunction")
    {
        const volVectorField gradAlpha1(fvc::grad(alpha1c));

        volScalarField Khf("Khf", Ks);
        volScalarField band
        (
            volScalarField::New("band", mesh, dimensionedScalar(dimless, 0))
        );

        heightFunctionCurvature(mesh).curvature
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

    // Capillary and recoil pressure jump
    surfaceScalarField pJumpf(liquidFace(sigma)*Kf);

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

        pJumpf += liquidFace(pRecoil);
    }

    surfaceTensionForce +=
        pJumpf
       *(
            fvc::interpolate(alpha2c)*fvc::snGrad(alphaLiquid)
          - fvc::interpolate(alphaLiquid)*fvc::snGrad(alpha2c)
        );

    // Marangoni stress
    const surfaceVectorField gradSigmaf(liquidFace(fvc::grad(sigma)));

    surfaceTensionForce +=
        (
            (gradSigmaf - (gradSigmaf & nHatf)*nHatf) & mesh.Sf()/mesh.magSf()
        )
       *fvc::interpolate(alpha1c)
       *(
            mag(fvc::interpolate(fvc::grad(alpha1c)))
          + mag(fvc::interpolate(fvc::grad(alpha2c)))
        );
}

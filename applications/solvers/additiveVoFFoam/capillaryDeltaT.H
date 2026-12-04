// Capillary wave limit (Brackbill et al. 1992) while a liquid-gas interface
// exists or is about to form
{
    const scalar maxCapillaryCo =
        runTime.controlDict().lookupOrDefault<scalar>("maxCapillaryCo", 1.0);

    // Largest surface tension of the liquid present
    const scalar sigmaMax =
        gMax(sigmaFunction->value(max(T, solidus)().primitiveField()));

    // Smallest cell spacing, coupled patches included
    scalar deltaCoeffMax = max(mesh.deltaCoeffs().primitiveField());
    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            deltaCoeffMax =
                max
                (
                    deltaCoeffMax,
                    max(mesh.deltaCoeffs().boundaryField()[patchi])
                );
        }
    }
    reduce(deltaCoeffMax, maxOp<scalar>());
    const scalar dxMin = 1.0/deltaCoeffMax;

    const scalar deltaTSigma =
        Foam::sqrt
        (
            (rho1.value() + rho2.value())*pow3(dxMin)
           /(4*constant::mathematical::pi*max(sigmaMax, small))
        );

    bool capillaryActive = false;
    {
        const surfaceScalarField alpha1f(fvc::interpolate(alpha1));
        const surfaceScalarField alphaLf
        (
            fvc::interpolate(max(alpha1 - alphaSolid, scalar(0)))
        );
        const surfaceScalarField Tf(fvc::interpolate(T));
        const surfaceScalarField dTf
        (
            fvc::interpolate
            (
                max(T - T.oldTime(), dimensionedScalar(dimTemperature, 0))
            )
        );
        const scalar steps = 2.0*runTime.deltaTValue()/runTime.deltaT0Value();

        auto active = [&]
        (
            const scalar a1,
            const scalar aL,
            const scalar t,
            const scalar dT
        )
        {
            return
                min(aL, 1 - a1) > 1e-3
             || (
                    min(a1, 1 - a1) > 1e-3
                 && t + steps*dT >= solidus.value()
                );
        };

        forAll(alpha1f, facei)
        {
            if
            (
                active(alpha1f[facei], alphaLf[facei], Tf[facei], dTf[facei])
            )
            {
                capillaryActive = true;
                break;
            }
        }

        // Faces of coupled patches
        forAll(alpha1f.boundaryField(), patchi)
        {
            if (capillaryActive || !alpha1f.boundaryField()[patchi].coupled())
            {
                continue;
            }

            const scalarField& a1p = alpha1f.boundaryField()[patchi];
            const scalarField& aLp = alphaLf.boundaryField()[patchi];
            const scalarField& Tp = Tf.boundaryField()[patchi];
            const scalarField& dTp = dTf.boundaryField()[patchi];

            forAll(a1p, i)
            {
                if (active(a1p[i], aLp[i], Tp[i], dTp[i]))
                {
                    capillaryActive = true;
                    break;
                }
            }
        }

        reduce(capillaryActive, orOp<bool>());
    }

    if (capillaryActive)
    {
        deltaT = min(deltaT, maxCapillaryCo*deltaTSigma);
    }
}

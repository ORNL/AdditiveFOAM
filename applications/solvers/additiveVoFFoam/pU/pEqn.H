{
    rAU = 1.0/UEqn.A();

    const surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU()));
    const surfaceScalarField rAUDf("rAUDf", rAUf/(1.0 + rAUf*Df));

    const volVectorField H(UEqn.H());

    volVectorField HbyA(constrainHbyA(rAU()*H, U, p_rgh));

    surfaceScalarField phiH("phiH", fvc::flux(rAU()*H));
    {
        const surfaceScalarField phiHbyAc(fvc::flux(HbyA));

        forAll(phiH.boundaryField(), patchi)
        {
            if (!phiH.boundaryField()[patchi].coupled())
            {
                phiH.boundaryFieldRef()[patchi] =
                    phiHbyAc.boundaryField()[patchi];
            }
        }
    }

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        (phiH + fvc::interpolate(rho*rAU())*fvc::ddtCorr(U, phi))
       /(1.0 + rAUf*Df)
    );

    if (p_rgh.needReference())
    {
        fvc::makeRelative(phiHbyA, U);
        adjustPhi(phiHbyA, U, p_rgh);
        fvc::makeAbsolute(phiHbyA, U);
    }

    const surfaceScalarField phig
    (
        (surfaceTensionForce - ghf*fvc::snGrad(rhok))*rAUDf*mesh.magSf()
    );

    phiHbyA += phig;

    constrainPressure(p_rgh, U, phiHbyA, rAUDf, MRF);

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix p_rghEqn
        (
            fvc::div(phiHbyA) - fvm::laplacian(rAUDf, p_rgh)
          + fvm::Sp(gasCompressibility, p_rgh)
          - gasCompressibility*p_rgh.oldTime()()
        );

        p_rghEqn.setReference
        (
            pressureReference.refCell(),
            getRefCellValue(p_rgh, pressureReference.refCell())
        );

        p_rghEqn.solve();

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA + p_rghEqn.flux();

            p_rgh.relax();

            U =
            (
                HbyA
              + rAU()*D*reconstruct(phi)
              + rAU()*reconstruct((phig + p_rghEqn.flux())/rAUDf - Df*phi)
            )/(1 + rAU()*D);

            U.correctBoundaryConditions();
        }
    }

    #include "continuityErrs.H"

    p == p_rgh + rhok*gh;

    if (p_rgh.needReference())
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pressureReference.refValue()
          - getRefCellValue(p, pressureReference.refCell())
        );
        p_rgh = p - rhok*gh;
    }
}

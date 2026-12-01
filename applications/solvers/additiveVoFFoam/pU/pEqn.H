{
    rAU = 1.0/UEqn.A();

    const surfaceScalarField rAUf("rAUf", 1.0/fvc::interpolate(UEqn.A()));
    const surfaceScalarField rAUDf("rAUDf", rAUf/(1.0 + rAUf*Df));

    const volVectorField H(UEqn.H());

    volVectorField HbyA(constrainHbyA(rAU()*H, U, p_rgh));

    surfaceScalarField phiH("phiH", rAUf*fvc::flux(H));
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

    // Mass flux and its old-time values, for a flux correction consistent
    // with the density-weighted face velocity of phiH
    surfaceScalarField phiRho("phiRho", fvc::interpolate(rho)*phi);
    phiRho.oldTimeRef() = fvc::interpolate(rho.oldTime())*phi.oldTime();
    if (U.nOldTimes() > 1)
    {
        phiRho.oldTimeRef().oldTimeRef() =
            fvc::interpolate(rho.oldTime().oldTime())
           *phi.oldTime().oldTime();
    }

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        (phiH + rAUf*fvc::ddtCorr(rho, U, phiRho))/(1.0 + rAUf*Df)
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
              + reconstruct(rAUf*((phig + p_rghEqn.flux())/rAUDf - Df*phi))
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

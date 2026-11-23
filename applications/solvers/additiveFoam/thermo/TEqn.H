{
    // Energy equation in conservative enthalpy form, linearized in T
    const dimensionedScalar rDeltaT = 1.0/runTime.deltaT();

    tmp<volScalarField> tFluxExplicit;

    if (explicitSolve)
    {
        tFluxExplicit =
            fvc::div(fvc::flux(phi, rhoH, "div(phi,T)"))
          - fvc::laplacian(kappa, T)
          - sources.qDot();
    }

    // Terms independent of the enthalpy state, assembled once per step
    tmp<surfaceScalarField> tRhoCpPhi;
    tmp<fvScalarMatrix> tTEqnStep;

    if (!explicitSolve)
    {
        tRhoCpPhi = phi*linearInterpolate(rhoCp);

        tTEqnStep =
            fvm::div(tRhoCpPhi(), T, "div(phi,T)")
          - fvm::laplacian(kappa, T)
          - sources.qDot();
    }

    tmp<volScalarField> tA;

    phaseChange.begin(nThermoCorr, thermoTol);

    while (phaseChange.loop())
    {
        fvScalarMatrix TEqn(T, dimPower);

        if (explicitSolve)
        {
            fv::EulerDdtScheme<scalar> euler(mesh);

            TEqn =
            (
                euler.fvmDdt(rhoCp, T) - euler.fvcDdt(rhoCp, T)
              + euler.fvcDdt(rhoH)
              + tFluxExplicit()
             ==
                phaseChange.latentSource(true)
            );
        }
        else
        {
            TEqn =
            (
                fvm::ddt(rhoCp, T) - fvc::ddt(rhoCp, T) + fvc::ddt(rhoH)
              + tTEqnStep()
              - fvc::div(tRhoCpPhi(), T, "div(phi,T)")
              + fvc::div(fvc::flux(phi, rhoH, "div(phi,T)"))
             ==
                phaseChange.latentSource()
            );
        }

        // Implicit temperature limit
        if (limitTemperature)
        {
            tA = dimensionedScalar(rhoCp.dimensions(), 1e15)*pos(T - Tmax);

            TEqn += rDeltaT*(fvm::Sp(tA(), T) - tA()*Tmax);
        }

        TEqn.solve();

        phaseChange.project(sensible);

        #include "thermo/updateEnthalpy.H"
    }

    if (limitTemperature)
    {
        Info<< "Temperature limit: removed power "
            << fvc::domainIntegrate(rDeltaT*tA()*(T - Tmax)).value()
            << " W" << endl;
    }

    #include "thermo/updateProperties.H"
}

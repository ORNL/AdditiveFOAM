{
    const surfaceScalarField alphaPhi2("alphaPhi2", phi - alphaPhi1);

    // Solid fraction follows the advected metal
    alphaSolid.oldTime();

    forAll(alphaSolid, celli)
    {
        const scalar alpha1cOld =
            min(max(alpha1.oldTime()[celli], scalar(0)), scalar(1));

        const scalar fs =
            alpha1cOld > small
          ? min(alphaSolid[celli]/alpha1cOld, scalar(1))
          : thermo.fs(T[celli]);

        alphaSolid[celli] = alpha1c[celli]*fs;
    }
    alphaSolid.correctBoundaryConditions();

    #include "thermo/updateProperties.H"
    #include "thermo/updateConductivity.H"

    // Energy equation in conservative enthalpy form, linearized in T
    phaseChange.begin(nThermoCorr, thermoTol);

    const labelList surfaceCells(sources.surfaceCells(alpha1));

    // Cooled area of each surface cell: its horizontal cross-section over
    // the cosine of the surface inclination
    scalarField coolingArea(surfaceCells.size(), 0);

    if (evaporationCoeff > 0 || emissivity > 0)
    {
        const cellBoxes& boxes = cellBoxes::New(mesh);
        const volVectorField gradAlpha(fvc::grad(alpha1c));

        forAll(surfaceCells, i)
        {
            const label celli = surfaceCells[i];

            const scalar cosTheta =
                max
                (
                    mag(gradAlpha[celli].z())/(mag(gradAlpha[celli]) + vSmall),
                    0.2
                );
            coolingArea[i] = mesh.V()[celli]/boxes.span(celli).z()/cosTheta;
        }
    }

    // Heat-capacity flux, convection and conduction at the start of the step
    const surfaceScalarField rhoCpPhi
    (
        "rhoCpPhi",
        rho1*alphaPhi1*linearInterpolate(Cp1)
      + rho2*alphaPhi2*linearInterpolate(Cp2)
    );

    // Upwind in both convection terms: their high-order parts cancel
    const fv::gaussConvectionScheme<scalar> upwindCp
    (
        mesh,
        rhoCpPhi,
        tmp<surfaceInterpolationScheme<scalar>>
        (
            new upwind<scalar>(mesh, rhoCpPhi)
        )
    );

    const fvScalarMatrix TEqnStep
    (
        upwindCp.fvmDiv(rhoCpPhi, T)
      - fvm::laplacian(kappa, T)
      - sources.qDot()
    );

    // Surface temperature minus the cell temperature at the start of the
    // step, for the surface cooling
    scalarField dTs(mesh.nCells(), 0);

    if (evaporationCoeff > 0 || emissivity > 0)
    {
        const volScalarField alphaLiquid
        (
            max(alpha1c - alphaSolid, scalar(0))
        );

        const surfaceTemperature surfaceT(alpha1, alpha1c, T);

        dTs = surfaceT.T(alphaLiquid)().primitiveField() - T.primitiveField();
    }

    while (phaseChange.loop())
    {
        #include "thermo/surfaceCooling.H"

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoCp, T)
          - fvc::ddt(rhoCp, T) + fvc::ddt(rhoH)
          + TEqnStep
          - upwindCp.fvcDiv(rhoCpPhi, T)
          + fvc::div(rhoHPhi)
         ==
            phaseChange.latentSource()
          - surfaceCoolingSu
          - fvm::Sp(surfaceCoolingSp, T)
        );

        TEqn.relax();
        TEqn.solve();

        phaseChange.project(sensible);

        #include "thermo/updateProperties.H"
    }

    if (evaporationCoeff > 0 || emissivity > 0)
    {
        Info<< "Surface cooling: evaporation " << evaporationPower
            << " W, radiation " << radiationPower
            << " W, area " << surfaceArea << " m2" << endl;
    }
}

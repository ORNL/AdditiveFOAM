//- Set solution controls for thermodynamic algorithm
label nThermoCorr =
    pimple.dict().lookupOrDefault<label>("nThermoCorrectors", 20);

scalar thermoTol =
    pimple.dict().lookupOrDefault<scalar>("thermoTolerance", 1e-6);

//- Optional temperature limit, the boiling point unless Tmax is given
const Switch limitTemperature
(
    pimple.dict().lookupOrDefault<Switch>("limitTemperature", false)
);

const dimensionedScalar Tmax
(
    "Tmax",
    dimTemperature,
    pimple.dict().lookupOrDefault<scalar>("Tmax", Tvap)
);

if (limitTemperature && Tmax.value() >= vGreat)
{
    FatalErrorInFunction
        << "limitTemperature needs Tmax or the vaporization entry of the "
        << "material" << exit(FatalError);
}

// Integrate the total power input to domain
const scalar totalPower = fvc::domainIntegrate(sources.qDot()).value();

Info<< "absorbed power: " << totalPower << endl;

//- prevent iteration of PIMPLE and THERMO where needed
bool beamOn(totalPower > small);

bool fluidInDomain((1 - gMin(alphaSolid)) > small);

if (!(beamOn || fluidInDomain))
{
    nThermoCorr = 1;
}

//- solve energy equation explicitly whenever possible
Switch explicitSolve =
    pimple.dict().lookupOrDefault<Switch>("explicitSolve", false);

if (explicitSolve)
{
    const volScalarField::Internal DiNumvf
    (
        fvc::surfaceSum
        (
            mesh.magSf()
           *fvc::interpolate(kappa)
           *mesh.surfaceInterpolation::deltaCoeffs()
        )
       /(mesh.V()*rhoCp)
       *runTime.deltaT()
    );

    explicitSolve = (gMax(DiNumvf) < 1.0) ? true : false;
}

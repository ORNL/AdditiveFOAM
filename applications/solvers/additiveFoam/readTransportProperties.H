IOdictionary transportProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

const solidLiquidThermo thermo(transportProperties, runTime);
const thermoPath& path = thermo.path();

const dimensionedScalar solidus("solidus", dimTemperature, thermo.solidus());
const dimensionedScalar liquidus("liquidus", dimTemperature, thermo.liquidus());

const dictionary& powderDict(transportProperties.subDict("powder"));

const Polynomial<3> CpPowder(powderDict.lookup("Cp"));
const Polynomial<3> kappaPowder(powderDict.lookup("kappa"));

const dimensionedScalar& rho = thermo.rho();
const dimensionedScalar& beta = thermo.beta();
const dimensionedScalar& Lf = thermo.Lf();

//- Mushy-zone constant
const dimensionedScalar Cu
(
    "Cu",
    dimless/dimTime,
    transportProperties.lookupOrDefault<scalar>("Cu", 1e10)
);

//- Boiling point, the default temperature limit
const scalar Tvap = thermo.Tvap();

//- Liquid dynamic viscosity [kg/(m s)]
const dimensionedScalar mu
(
    "mu",
    dimDynamicViscosity,
    transportProperties.lookup("mu")
);

//- Liquid kinematic viscosity [m^2/s]
const dimensionedScalar nu
(
    "nu",
    dimDynamicViscosity/dimDensity,
    mu.value() / rho.value()
);

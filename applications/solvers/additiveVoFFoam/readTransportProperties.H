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

//- Metal
const solidLiquidThermo thermo(transportProperties, runTime);
const thermoPath& path = thermo.path();

const dimensionedScalar solidus("solidus", dimTemperature, thermo.solidus());
const dimensionedScalar liquidus("liquidus", dimTemperature, thermo.liquidus());

const dimensionedScalar& rho1 = thermo.rho();
const dimensionedScalar& beta1 = thermo.beta();
const dimensionedScalar& Lf = thermo.Lf();

const dimensionedScalar mu1
(
    "mu",
    dimDynamicViscosity,
    transportProperties.lookup("mu")
);

//- Mushy-zone constant
const dimensionedScalar Cu
(
    "Cu",
    dimless/dimTime,
    transportProperties.lookupOrDefault<scalar>("Cu", 1e10)
);

//- Surface tension at the liquidus and its temperature coefficient
const dimensionedScalar sigma0
(
    "sigma",
    dimForce/dimLength,
    transportProperties.lookup("sigma")
);

const dimensionedScalar dSigmadT
(
    "dSigmadT",
    dimForce/dimLength/dimTemperature,
    transportProperties.lookup<scalar>("dSigmadT")
);

//- Optional recoil pressure, 0.54*p0*exp(Lv*M/R*(1/Tvap - 1/T))
const bool recoil(thermo.vaporization());
const scalar Tvap(thermo.Tvap());
const scalar TvapTheta
(
    thermo.Lv()*thermo.M()/constant::physicoChemical::R.value()
);
const scalar pRecoil0(0.54*thermo.p0());

//- Hertz-Knudsen evaporation coefficient with the Anisimov back flux
const scalar evaporationCoeff
(
    recoil
  ? 0.82*thermo.p0()*thermo.Lv()
   *Foam::sqrt
    (
        thermo.M()
       /(2*constant::mathematical::pi*constant::physicoChemical::R.value())
    )
  : 0
);

//- Surface radiation
const scalar emissivity
(
    transportProperties.lookupOrDefault<scalar>("emissivity", 0)
);
const scalar Tambient
(
    transportProperties.lookupOrDefault<scalar>("Tambient", 300)
);

//- Gas
const dictionary& gasDict(transportProperties.subDict("gas"));

const dimensionedScalar rho2("rho", dimDensity, gasDict.lookup("rho"));
const dimensionedScalar mu2("mu", dimDynamicViscosity, gasDict.lookup("mu"));
const dimensionedScalar beta2
(
    "beta",
    dimless/dimTemperature,
    gasDict.lookupOrDefault<scalar>("beta", 0)
);
const Polynomial<3> CpGas(gasDict.lookup("Cp"));
const Polynomial<3> kappaGas(gasDict.lookup("kappa"));

//- Interface curvature: smoothed or heightFunction
const word curvature
(
    transportProperties.lookupOrDefault<word>("curvature", "smoothed")
);

if (curvature != "smoothed" && curvature != "heightFunction")
{
    FatalIOErrorInFunction(transportProperties)
        << "Unknown curvature " << curvature
        << ", valid are smoothed and heightFunction" << exit(FatalIOError);
}

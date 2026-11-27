//- Thermal conductivity at the current temperature
{
    auto k = [&](const scalar a, const scalar aSolid, const scalar t)
    {
        const scalar ac = min(max(a, scalar(0)), scalar(1));
        const scalar f =
            ac > small
          ? min(max(aSolid/ac, scalar(0)), scalar(1))
          : thermo.fs(t);

        return ac*thermo.kappa(t, f) + (1 - ac)*kappaGas.value(t);
    };

    scalarField& kappaCells = kappa.primitiveFieldRef();

    forAll(T, celli)
    {
        kappaCells[celli] = k(alpha1[celli], alphaSolid[celli], T[celli]);
    }

    forAll(T.boundaryField(), patchi)
    {
        const scalarField& Tp = T.boundaryField()[patchi];
        const scalarField& alpha1p = alpha1.boundaryField()[patchi];
        const scalarField& alphaSolidp = alphaSolid.boundaryField()[patchi];
        scalarField& kappap = kappa.boundaryFieldRef()[patchi];

        forAll(Tp, facei)
        {
            kappap[facei] = k(alpha1p[facei], alphaSolidp[facei], Tp[facei]);
        }
    }
}

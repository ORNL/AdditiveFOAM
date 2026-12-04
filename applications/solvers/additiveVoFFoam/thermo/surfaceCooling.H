// Evaporative and radiative cooling of the surface cells at the surface
// temperature, linearized in the cell temperature
{
    surfaceCoolingSp.primitiveFieldRef() = 0;
    surfaceCoolingSu.primitiveFieldRef() = 0;
    evaporationPower = 0;
    radiationPower = 0;
    surfaceArea = 0;

    if (evaporationCoeff > 0 || emissivity > 0)
    {
        const scalar sigmaSB = constant::physicoChemical::sigma.value();

        scalarField& Sp = surfaceCoolingSp.primitiveFieldRef();
        scalarField& Su = surfaceCoolingSu.primitiveFieldRef();

        forAll(surfaceCells, i)
        {
            const label celli = surfaceCells[i];
            const scalar t = max(T[celli] + dTs[celli], scalar(1));
            const scalar area = coolingArea[i];

            scalar q = 0, dqdT = 0;
            if (evaporationCoeff > 0)
            {
                const scalar qe =
                    evaporationCoeff*Foam::exp(TvapTheta*(1.0/Tvap - 1.0/t))/Foam::sqrt(t);
                q += qe;
                dqdT += qe*(TvapTheta/sqr(t) - 0.5/t);
                evaporationPower += qe*area;
            }
            if (emissivity > 0)
            {
                const scalar qr = emissivity*sigmaSB*(pow4(t) - pow4(Tambient));
                q += qr;
                dqdT += 4*emissivity*sigmaSB*pow3(t);
                radiationPower += qr*area;
            }
            surfaceArea += area;

            Sp[celli] = dqdT*area/mesh.V()[celli];
            Su[celli] = (q - dqdT*T[celli])*area/mesh.V()[celli];
        }

        reduce(evaporationPower, sumOp<scalar>());
        reduce(radiationPower, sumOp<scalar>());
        reduce(surfaceArea, sumOp<scalar>());
    }
}

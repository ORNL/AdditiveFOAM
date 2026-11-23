// Heat capacity and sensible enthalpy; primitiveFieldRef() keeps the old-time fields
{
    scalarField& rhoCpCells = rhoCp.primitiveFieldRef();
    scalarField& rhoHCells = rhoH.primitiveFieldRef();

    forAll(T, celli)
    {
        rhoCpCells[celli] = rho.value()*sensible.Cp(celli, T[celli], alphaSolid[celli]);
        rhoHCells[celli] = rho.value()*sensible.h(celli, T[celli]);
    }

    rhoCp.correctBoundaryConditions();
    rhoH.correctBoundaryConditions();
}

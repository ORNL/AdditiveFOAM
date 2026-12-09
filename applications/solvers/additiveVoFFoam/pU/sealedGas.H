{
    // Gas sealed by drag-locked solid: gas cells that no path of faces the
    // drag does not lock joins to a fixed-pressure boundary. A face is locked
    // when its drag outweighs inertia over the time step, rAUf*Df >= 1.
    // Sealed gas is compressed and expanded isothermally; gas enclosed by
    // liquid stays incompressible
    sealedGas = Zero;
    gasCompressibility = Zero;

    if (!p_rgh.needReference())
    {
        const scalarField& alpha = alpha1c.primitiveField();

        const surfaceScalarField lockNumber
        (
            fvc::interpolate(1.0/UEqn.A())*Df
        );

        const scalarField& lockI = lockNumber.primitiveField();

        boolList lockedB(mesh.nFaces() - mesh.nInternalFaces(), true);
        forAll(lockNumber.boundaryField(), patchi)
        {
            const fvsPatchScalarField& lp = lockNumber.boundaryField()[patchi];

            if (lp.patch().coupled())
            {
                const label start =
                    lp.patch().start() - mesh.nInternalFaces();

                forAll(lp, i)
                {
                    lockedB[start + i] = lp[i] >= 1;
                }
            }
        }

        // Cells joined to a fixed-pressure boundary: a front advancing from
        // these boundaries across unlocked faces, continued across
        // processor boundaries
        boolList open(mesh.nCells(), false);
        DynamicList<label> front;

        forAll(p_rgh.boundaryField(), patchi)
        {
            const fvPatchScalarField& pp = p_rgh.boundaryField()[patchi];

            if (!pp.coupled() && pp.fixesValue())
            {
                const labelUList& faceCells = pp.patch().faceCells();

                forAll(faceCells, i)
                {
                    if (!open[faceCells[i]])
                    {
                        open[faceCells[i]] = true;
                        front.append(faceCells[i]);
                    }
                }
            }
        }

        const cellList& cells = mesh.cells();
        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const labelList& faceOwner = mesh.faceOwner();

        do
        {
            while (front.size())
            {
                const label celli = front.remove();
                const cell& c = cells[celli];

                forAll(c, i)
                {
                    const label facei = c[i];

                    if (facei < mesh.nInternalFaces() && lockI[facei] < 1)
                    {
                        const label nbri =
                            owner[facei] == celli
                          ? neighbour[facei]
                          : owner[facei];

                        if (!open[nbri])
                        {
                            open[nbri] = true;
                            front.append(nbri);
                        }
                    }
                }
            }

            boolList nbrOpen;
            syncTools::swapBoundaryCellList(mesh, open, nbrOpen);

            forAll(nbrOpen, bFacei)
            {
                const label celli = faceOwner[mesh.nInternalFaces() + bFacei];

                if (nbrOpen[bFacei] && !lockedB[bFacei] && !open[celli])
                {
                    open[celli] = true;
                    front.append(celli);
                }
            }
        } while (returnReduce(front.size(), sumOp<label>()));

        // Absolute pressure at the start of the time step
        const scalarField pAbs
        (
            p_rgh.oldTime().primitiveField()
          + rhok.primitiveField()*gh.primitiveField()
          + pRef.value()
        );

        label nSealed = 0;
        scalar pAbsMin = great;

        forAll(alpha, celli)
        {
            if (alpha[celli] < 0.01 && !open[celli])
            {
                sealedGas[celli] = 1;
                pAbsMin = min(pAbsMin, pAbs[celli]);
                nSealed++;
            }
        }

        reduce(pAbsMin, minOp<scalar>());

        if (pAbsMin <= 0)
        {
            FatalErrorInFunction
                << "Absolute pressure of sealed gas " << pAbsMin
                << " Pa is not positive. The reference pressure pRef is "
                << pRef.value() << " Pa; set it in constant/pRef"
                << exit(FatalError);
        }

        forAll(sealedGas, celli)
        {
            if (sealedGas[celli] > 0)
            {
                gasCompressibility[celli] =
                    (1 - alpha[celli])/(pAbs[celli]*runTime.deltaTValue());
            }
        }

        Info<< "Sealed gas: cells " << returnReduce(nSealed, sumOp<label>())
            << endl;
    }
}

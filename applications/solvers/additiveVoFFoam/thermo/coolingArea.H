// Cooled area of each surface cell: its horizontal cross-section over the
// cosine of the surface inclination, from the slopes of the column heights

const cellBoxes& boxes = cellBoxes::New(mesh);
const labelList& column = boxes.column();
const vectorField& C = mesh.C();
const label nColumns = boxes.nColumns();

// Height of the surface in each column: the metal in a window of nine cells
// about the surface cell above the bottom of the window
scalarField zSurface(nColumns, -vGreat);
scalarField dzSurface(nColumns, 0);
forAll(surfaceCells, i)
{
    const label celli = surfaceCells[i];
    zSurface[column[celli]] = C[celli].z();
    dzSurface[column[celli]] = boxes.span(celli).z();
}
Pstream::listCombineGather(zSurface, maxEqOp<scalar>());
Pstream::listCombineScatter(zSurface);
Pstream::listCombineGather(dzSurface, maxEqOp<scalar>());
Pstream::listCombineScatter(dzSurface);

scalarField hMetal(nColumns, 0);
scalarField zBottom(nColumns, vGreat);
forAll(C, celli)
{
    const label coli = column[celli];

    if
    (
        zSurface[coli] > -0.5*vGreat
     && mag(C[celli].z() - zSurface[coli]) < 4.5*dzSurface[coli]
    )
    {
        hMetal[coli] += alpha1c[celli]*boxes.span(celli).z();
        zBottom[coli] = min(zBottom[coli], boxes.min()[celli].z());
    }
}
Pstream::listCombineGather(hMetal, plusEqOp<scalar>());
Pstream::listCombineScatter(hMetal);
Pstream::listCombineGather(zBottom, minEqOp<scalar>());
Pstream::listCombineScatter(zBottom);

// Column height on every cell, -1 where the column holds no surface
volScalarField hColumn
(
    volScalarField::New("hColumn", mesh, dimensionedScalar(dimLength, -1))
);
forAll(C, celli)
{
    const label coli = column[celli];
    if (zSurface[coli] > -0.5*vGreat)
    {
        hColumn[celli] = zBottom[coli] + hMetal[coli];
    }
}
hColumn.correctBoundaryConditions();

// Cell centers, with those of the neighbors across coupled faces
volVectorField Ccoupled
(
    volVectorField::New("Ccoupled", mesh, dimensionedVector(dimLength, Zero))
);
Ccoupled.primitiveFieldRef() = C;
Ccoupled.correctBoundaryConditions();

labelList surfaceIndex(mesh.nCells(), -1);
forAll(surfaceCells, i)
{
    surfaceIndex[surfaceCells[i]] = i;
}

// One-sided slopes of the column height toward the +x, -x, +y and -y
// neighbors of each surface cell: sum and count
List<FixedList<scalar, 4>> slopeSum(surfaceCells.size());
List<FixedList<scalar, 4>> slopeCount(surfaceCells.size());
forAll(slopeSum, i)
{
    slopeSum[i] = scalar(0);
    slopeCount[i] = scalar(0);
}

auto addSlope = [&]
(
    const label celli,
    const vector& nf,
    const scalar hNbr,
    const vector& CNbr
)
{
    const label i = surfaceIndex[celli];
    if (i < 0 || hNbr < 0 || hColumn[celli] < 0) return;

    label dir = -1;
    if (mag(nf.x()) > 0.9) dir = 0;
    if (mag(nf.y()) > 0.9) dir = 1;
    if (dir < 0) return;

    const scalar d = CNbr[dir] - C[celli][dir];
    if (mag(d) < vSmall) return;

    const label side = 2*dir + (d > 0 ? 0 : 1);
    slopeSum[i][side] += (hNbr - hColumn[celli])/d;
    slopeCount[i][side] += 1;
};

{
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const vectorField& Sf = mesh.Sf();
    const scalarField& magSf = mesh.magSf();

    forAll(neighbour, facei)
    {
        const vector nf(Sf[facei]/magSf[facei]);
        const label own = owner[facei];
        const label nei = neighbour[facei];
        addSlope(own, nf, hColumn[nei], C[nei]);
        addSlope(nei, nf, hColumn[own], C[own]);
    }
}

forAll(mesh.boundary(), patchi)
{
    const fvPatch& pp = mesh.boundary()[patchi];

    if (pp.coupled())
    {
        const scalarField hNbr
        (
            hColumn.boundaryField()[patchi].patchNeighbourField()
        );
        const vectorField CNbr
        (
            Ccoupled.boundaryField()[patchi].patchNeighbourField()
        );
        const labelUList& faceCells = pp.faceCells();
        const vectorField nf(pp.nf());

        forAll(faceCells, pFacei)
        {
            addSlope(faceCells[pFacei], nf[pFacei], hNbr[pFacei], CNbr[pFacei]);
        }
    }
}

// Slope in each direction: harmonic mean of the two one-sided slopes, zero
// where they differ in sign; the one side at a wall
auto limitedSlope = []
(
    const scalar sumA,
    const scalar countA,
    const scalar sumB,
    const scalar countB
)
{
    if (countA > 0 && countB > 0)
    {
        const scalar sA = sumA/countA;
        const scalar sB = sumB/countB;
        return sA*sB > 0 ? 2*sA*sB/(sA + sB) : scalar(0);
    }
    if (countA > 0) return sumA/countA;
    if (countB > 0) return sumB/countB;
    return scalar(0);
};

forAll(surfaceCells, i)
{
    const label celli = surfaceCells[i];

    const scalar sx =
        limitedSlope
        (
            slopeSum[i][0], slopeCount[i][0], slopeSum[i][1], slopeCount[i][1]
        );
    const scalar sy =
        limitedSlope
        (
            slopeSum[i][2], slopeCount[i][2], slopeSum[i][3], slopeCount[i][3]
        );

    const scalar cosTheta = max(1/Foam::sqrt(1 + sqr(sx) + sqr(sy)), 0.2);

    coolingArea[i] = mesh.V()[celli]/boxes.span(celli).z()/cosTheta;
}

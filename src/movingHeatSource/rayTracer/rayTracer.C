/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 Oak Ridge National Laboratory
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "rayTracer.H"
#include "heatSourceModel.H"
#include "absorptionModel.H"
#include "cellBoxes.H"
#include "fvcAverage.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

inline Foam::label Foam::rayTracer::find(const labelVector& k) const
{
    for (direction i = 0; i < 3; i++)
    {
        if (k[i] < 0 || k[i] >= n_[i])
        {
            return -1;
        }
    }

    return k.x() + n_.x()*(k.y() + n_.y()*k.z());
}


Foam::scalar Foam::rayTracer::alpha(const point& p) const
{
    const Vector<label>& D = mesh_.solutionD();

    // Cell centers around the point and their weights
    labelVector k0(Zero);
    vector w(Zero);
    for (direction i = 0; i < 3; i++)
    {
        if (D[i] > 0)
        {
            const scalar u = (p[i] - origin_[i])/delta_[i] - 0.5;
            k0[i] = label(floor(u));
            w[i] = u - k0[i];
        }
    }

    scalar sum = 0;
    scalar missing = 0;
    scalar fMax = 0;

    for (label i = 0; i < 2; i++)
    {
        for (label j = 0; j < 2; j++)
        {
            for (label l = 0; l < 2; l++)
            {
                const scalar wi =
                    (i ? w[0] : 1 - w[0])
                   *(j ? w[1] : 1 - w[1])
                   *(l ? w[2] : 1 - w[2]);

                if (wi == 0)
                {
                    continue;
                }

                const label m =
                    find(labelVector(k0[0] + i, k0[1] + j, k0[2] + l));

                if (m < 0 || f_[m] < 0)
                {
                    missing += wi;
                }
                else
                {
                    sum += wi*f_[m];
                    fMax = max(fMax, f_[m]);
                }
            }
        }
    }

    return fMax > 0.5 ? sum + missing : sum;
}


Foam::vector Foam::rayTracer::normal
(
    const point& p,
    const vector& d
) const
{
    const Vector<label>& D = mesh_.solutionD();

    // Gaussian weights of this width in cells, cut at 2.5 widths
    const scalar sigma = 0.6;
    const scalar rMax = 2.5*sigma;
    const label nr = label(ceil(rMax)) + 1;

    // Point and nearest cell in cell units
    vector u(Zero);
    labelVector k0(Zero);
    labelVector n(Zero);
    for (direction i = 0; i < 3; i++)
    {
        if (D[i] > 0)
        {
            u[i] = (p[i] - origin_[i])/delta_[i];
            k0[i] = label(floor(u[i]));
            n[i] = nr;
        }
    }

    scalar sw = 0;
    scalar swf = 0;
    vector swr(Zero);
    vector swfr(Zero);
    symmTensor swrr(Zero);

    for (label i = -n[0]; i <= n[0]; i++)
    {
        for (label j = -n[1]; j <= n[1]; j++)
        {
            for (label l = -n[2]; l <= n[2]; l++)
            {
                const labelVector k(k0[0] + i, k0[1] + j, k0[2] + l);

                vector r(Zero);
                for (direction m = 0; m < 3; m++)
                {
                    if (D[m] > 0)
                    {
                        r[m] = k[m] + 0.5 - u[m];
                    }
                }

                const scalar r2 = magSqr(r);
                if (r2 > sqr(rMax))
                {
                    continue;
                }

                const label m = find(k);
                if (m < 0 || f_[m] < 0)
                {
                    continue;
                }

                const scalar w = exp(-0.5*r2/sqr(sigma));

                sw += w;
                swf += w*f_[m];
                swr += w*r;
                swfr += w*f_[m]*r;
                swrr += w*sqr(r);
            }
        }
    }

    if (sw < small)
    {
        return -d;
    }

    // Plane f = c + g.r: eliminate c
    symmTensor A(swrr - sqr(swr)/sw);
    vector b(swfr - swr*swf/sw);

    for (direction m = 0; m < 3; m++)
    {
        if (D[m] < 0)
        {
            b[m] = 0;
        }
    }
    if (D[0] < 0) { A.xx() = 1; A.xy() = 0; A.xz() = 0; }
    if (D[1] < 0) { A.yy() = 1; A.xy() = 0; A.yz() = 0; }
    if (D[2] < 0) { A.zz() = 1; A.xz() = 0; A.yz() = 0; }

    if (mag(det(A)) < small*pow3(sw))
    {
        return -d;
    }

    // Gradient per length
    const vector g(cmptDivide(inv(A) & b, delta_));
    const scalar magG = mag(g);

    return magG > vSmall ? vector(-g/magG) : vector(-d);
}


void Foam::rayTracer::deposit
(
    labelVector k,
    const vector& n,
    const scalar power,
    DynamicList<label>& cells,
    DynamicList<scalar>& powers
) const
{
    label m = find(k);

    if (m < 0 || f_[m] < 0)
    {
        return;
    }

    if (f_[m] <= 0.5)
    {
        direction axis = 0;
        for (direction i = 1; i < 3; i++)
        {
            // Ties to the first axis, whatever the round-off
            if (mag(n[i]) > mag(n[axis]) + 1e-9)
            {
                axis = i;
            }
        }
        const label step = n[axis] > 0 ? -1 : 1;

        for (label layer = 0; layer < 2 && f_[m] <= 0.5; layer++)
        {
            k[axis] += step;
            const label next = find(k);

            if (next < 0 || f_[next] <= f_[m])
            {
                break;
            }
            m = next;
        }
    }

    cells.append(m);
    powers.append(power);
}


Foam::scalar Foam::rayTracer::trace
(
    point p,
    vector d,
    labelVector k,
    const scalar power,
    const absorptionModel& absorption,
    const scalar aspectRatio,
    const label maxReflections,
    DynamicList<label>& cells,
    DynamicList<scalar>& powers
) const
{
    const Vector<label>& D = mesh_.solutionD();

    // A ray ends below this part of its power
    const scalar tolerance = 1e-3;

    // Samples of the metal fraction per cell crossed
    const label nSamples = 4;

    scalar dMin = great;
    scalar dMax = 0;
    for (direction i = 0; i < 3; i++)
    {
        if (D[i] > 0)
        {
            dMin = min(dMin, delta_[i]);
            dMax = max(dMax, delta_[i]);
        }
    }

    scalar P = power;
    label nReflections = 0;

    // Electric field amplitudes, real and imaginary parts, of two waves of
    // orthogonal linear polarization and half the power each: an unpolarized
    // ray
    vector Er[2], Ei[2];
    {
        direction axis = 0;
        for (direction i = 1; i < 3; i++)
        {
            if (mag(d[i]) < mag(d[axis]))
            {
                axis = i;
            }
        }
        vector e(Zero);
        e[axis] = 1;
        e = d ^ e;
        e /= mag(e);

        Er[0] = sqrt(0.5*power)*e;
        Er[1] = sqrt(0.5*power)*(d ^ e);
        Ei[0] = Zero;
        Ei[1] = Zero;
    }

    // After a reflection the ray may start in metal: it walks out of it, or
    // leaves its power there beyond a cell
    bool inside = false;
    scalar insideLength = 0;

    const label nSteps =
        4*(n_.x() + n_.y() + n_.z() + 6)*(maxReflections + 1);

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        for (direction i = 0; i < 3; i++)
        {
            if (k[i] < -1 || k[i] > n_[i])
            {
                return power - P;
            }
        }

        // Exit of the cell along the ray
        scalar tExit = great;
        label exitAxis = -1;
        for (direction i = 0; i < 3; i++)
        {
            if (D[i] > 0 && d[i] != 0)
            {
                const scalar face =
                    origin_[i] + (k[i] + (d[i] > 0 ? 1 : 0))*delta_[i];
                const scalar t = max((face - p[i])/d[i], scalar(0));

                // Ties to the first axis, whatever the round-off
                if (t < tExit - 1e-9*dMin)
                {
                    tExit = t;
                    exitAxis = i;
                }
            }
        }
        if (exitAxis < 0)
        {
            break;
        }

        // Outside the block the ray is away from the surface
        if (inside || find(k) >= 0)
        {
            scalar t0 = 0;
            scalar tHit = -1;

            for (label s = 1; s <= nSamples && tHit < 0; s++)
            {
                const scalar t = tExit*s/nSamples;
                const scalar a = alpha(p + t*d);

                if (inside)
                {
                    if (a < 0.5)
                    {
                        inside = false;
                    }
                    else
                    {
                        insideLength += t - t0;

                        if (insideLength > 1.5*dMax)
                        {
                            deposit(k, -d, P, cells, powers);
                            return power;
                        }
                    }
                }
                else if (a >= 0.5)
                {
                    // Bisect the crossing
                    scalar lo = t0;
                    scalar hi = t;
                    for (label iter = 0; iter < 12; iter++)
                    {
                        const scalar mid = 0.5*(lo + hi);

                        if (alpha(p + mid*d) >= 0.5)
                        {
                            hi = mid;
                        }
                        else
                        {
                            lo = mid;
                        }
                    }
                    tHit = hi;
                }

                t0 = t;
            }

            if (tHit >= 0)
            {
                p += tHit*d;

                vector n(normal(p, d));
                scalar dn = d & n;
                if (dn >= 0)
                {
                    n = -d;
                    dn = -1;
                }

                const vector dr(d - 2*dn*n);

                // Absorbed part: the power lost by the s and p parts of the
                // waves, else the absorptivity at the incidence angle
                scalar absorbed = 0;
                std::complex<scalar> rs, rp;

                if (absorption.reflection(-dn, rs, rp))
                {
                    // Directions of s, and of p before and after the
                    // reflection
                    vector s(d ^ n);
                    const scalar magS = mag(s);
                    s /= max(magS, vSmall);
                    const vector pIn(d ^ s);
                    const vector pOut(dr ^ s);

                    scalar reflected = 0;
                    for (label j = 0; j < 2; j++)
                    {
                        if (magS > small)
                        {
                            const std::complex<scalar> Es
                            (
                                rs*std::complex<scalar>(Er[j] & s, Ei[j] & s)
                            );
                            const std::complex<scalar> Ep
                            (
                                rp
                               *std::complex<scalar>(Er[j] & pIn, Ei[j] & pIn)
                            );

                            Er[j] = Es.real()*s + Ep.real()*pOut;
                            Ei[j] = Es.imag()*s + Ep.imag()*pOut;
                        }
                        else
                        {
                            // Normal incidence: rp = -rs, both reflect alike
                            const vector a(Er[j]);
                            Er[j] = rs.real()*a - rs.imag()*Ei[j];
                            Ei[j] = rs.imag()*a + rs.real()*Ei[j];
                        }

                        reflected += magSqr(Er[j]) + magSqr(Ei[j]);
                    }

                    absorbed = P - reflected;
                }
                else
                {
                    absorbed = absorption.eta(aspectRatio, -dn)*P;
                }

                deposit(k, n, absorbed, cells, powers);
                P -= absorbed;

                if (nReflections == maxReflections || P < tolerance*power)
                {
                    break;
                }
                nReflections++;

                // Leave the surface before the next search
                d = dr;
                p += 1e-3*dMin*d;
                inside = alpha(p) >= 0.5;
                insideLength = 0;

                continue;
            }
        }

        p += tExit*d;
        k[exitAxis] += d[exitAxis] > 0 ? 1 : -1;
    }

    return power - P;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rayTracer::rayTracer
(
    const volScalarField& alpha,
    const boundBox& box
)
:
    mesh_(alpha.mesh()),
    origin_(Zero),
    delta_(Zero),
    n_(Zero),
    f_(),
    cell_()
{
    // Less metal counts as gas, more is full
    const scalar alphaMix = 0.05;
    const scalar alphaHi = 1e-3;

    // Cells kept below the lowest and above the highest surface cell: the
    // cells that the fit of the normal reaches
    const label nLayers = 7;

    const Vector<label>& D = mesh_.solutionD();
    const vectorField& C = mesh_.C();
    const cellBoxes& boxes = cellBoxes::New(mesh_);

    auto inBox = [&](const label celli)
    {
        return
            C[celli].x() >= box.min().x() && C[celli].x() <= box.max().x()
         && C[celli].y() >= box.min().y() && C[celli].y() <= box.max().y();
    };

    // Surface cells: partly metal, or full beside a gas cell
    volScalarField gas("gas", alpha);
    {
        scalarField& g = gas.primitiveFieldRef();
        forAll(g, celli)
        {
            g[celli] = alpha[celli] <= alphaMix ? 1 : 0;
        }
        gas.correctBoundaryConditions();
    }
    const tmp<volScalarField> tnearGas(fvc::average(gas));
    const volScalarField& nearGas = tnearGas();

    DynamicList<label> surface;
    forAll(alpha, celli)
    {
        if
        (
            inBox(celli)
         && alpha[celli] > alphaMix
         && (alpha[celli] < 1 - alphaHi || nearGas[celli] > 0)
        )
        {
            surface.append(celli);
        }
    }

    if (!returnReduce(surface.size(), sumOp<label>()))
    {
        return;
    }

    // Cell size: the most common size of the surface cells, binned to 1e-4
    // relative, and the smallest in that bin; neither depends on the
    // decomposition
    auto bin = [](const scalar s)
    {
        return label(round(1e4*log(s)));
    };

    for (direction i = 0; i < 3; i++)
    {
        typedef HashTable<label, label, Hash<label>> countTable;
        countTable count;
        forAll(surface, j)
        {
            count(bin(boxes.span(surface[j])[i]))++;
        }
        Pstream::mapCombineGather(count, plusEqOp<label>());
        Pstream::mapCombineScatter(count);

        label mode = labelMin;
        label most = 0;
        forAllConstIter(countTable, count, iter)
        {
            if (iter() > most || (iter() == most && iter.key() < mode))
            {
                most = iter();
                mode = iter.key();
            }
        }

        delta_[i] = great;
        forAll(surface, j)
        {
            const scalar s = boxes.span(surface[j])[i];
            if (bin(s) == mode)
            {
                delta_[i] = min(delta_[i], s);
            }
        }
    }
    reduce(delta_, minOp<vector>());

    // Height: the surface cells and the layers on either side
    scalar zLow = great;
    scalar zHigh = -great;
    forAll(surface, j)
    {
        zLow = min(zLow, C[surface[j]].z());
        zHigh = max(zHigh, C[surface[j]].z());
    }
    reduce(zLow, minOp<scalar>());
    reduce(zHigh, maxOp<scalar>());
    zLow -= (nLayers + 0.5)*delta_.z();
    zHigh += (nLayers + 0.5)*delta_.z();

    // Cells of the block: in the box, within the height and of that size
    auto inBlock = [&](const label celli)
    {
        if (!inBox(celli) || C[celli].z() < zLow || C[celli].z() > zHigh)
        {
            return false;
        }
        for (direction i = 0; i < 3; i++)
        {
            if
            (
                D[i] > 0
             && mag(boxes.span(celli)[i] - delta_[i]) > 1e-3*delta_[i]
            )
            {
                return false;
            }
        }
        return true;
    };

    point lower(point::uniform(great));
    point upper(point::uniform(-great));
    forAll(alpha, celli)
    {
        if (inBlock(celli))
        {
            lower = min(lower, boxes.min()[celli]);
            upper = max(upper, boxes.max()[celli]);
        }
    }
    reduce(lower, minOp<point>());
    reduce(upper, maxOp<point>());

    if (lower.x() > upper.x())
    {
        return;
    }

    const boundBox& bounds = mesh_.bounds();
    for (direction i = 0; i < 3; i++)
    {
        if (D[i] < 0)
        {
            origin_[i] = bounds.min()[i];
            delta_[i] = bounds.span()[i];
            n_[i] = 1;
        }
        else
        {
            origin_[i] = lower[i];
            n_[i] = label(round((upper[i] - lower[i])/delta_[i]));
        }
    }

    f_.setSize(n_.x()*n_.y()*n_.z(), -1);
    cell_.setSize(f_.size(), -1);

    forAll(alpha, celli)
    {
        if (!inBlock(celli))
        {
            continue;
        }

        // Cells off the lattice of the block are left out
        labelVector k(Zero);
        bool onLattice = true;
        for (direction i = 0; i < 3; i++)
        {
            if (D[i] > 0)
            {
                const scalar u = (boxes.min()[celli][i] - origin_[i])/delta_[i];
                k[i] = label(round(u));
                onLattice = onLattice && mag(u - k[i]) < 1e-3;
            }
        }

        const label m = find(k);
        if (onLattice && m >= 0)
        {
            f_[m] = alpha[celli] > alphaMix ? min(alpha[celli], scalar(1)) : 0;
            cell_[m] = celli;
        }
    }

    // Cells of the other processors: each cell is on one processor only
    Pstream::listCombineGather(f_, maxEqOp<scalar>());
    Pstream::listCombineScatter(f_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rayTracer::trace
(
    const point& position,
    const scalar power,
    const heatSourceModel& heatSource,
    const absorptionModel& absorption,
    const scalar aspectRatio,
    const label maxReflections,
    const label raysPerCell,
    scalarField& qDot,
    scalar& absorbedPower,
    scalar& reflectedPower
) const
{
    absorbedPower = 0;
    reflectedPower = power;

    if (!f_.size())
    {
        return;
    }

    const Vector<label>& D = mesh_.solutionD();

    // Cell columns under the beam
    const boundBox& bounds = heatSource.bounds();

    label kLow[2], kHigh[2], nSub[2];
    for (direction i = 0; i < 2; i++)
    {
        if (D[i] < 0)
        {
            kLow[i] = kHigh[i] = 0;
            nSub[i] = 1;
        }
        else
        {
            const scalar lo =
                max(position[i] + bounds.min()[i], mesh_.bounds().min()[i]);
            const scalar hi =
                min(position[i] + bounds.max()[i], mesh_.bounds().max()[i]);

            kLow[i] = label(floor((lo - origin_[i])/delta_[i] + 1e-6));
            kHigh[i] = label(ceil((hi - origin_[i])/delta_[i] - 1e-6)) - 1;
            nSub[i] = max(raysPerCell, label(1));
        }
    }

    // Rays in a fixed order, starting above the block
    const label kTop = n_.z();
    const scalar zTop = origin_.z() + (kTop + 0.5)*delta_.z();

    DynamicList<point> start;
    DynamicList<labelVector> column;
    DynamicList<scalar> weight;
    scalar sumWeights = 0;

    for (label i = kLow[0]; i <= kHigh[0]; i++)
    {
        for (label j = kLow[1]; j <= kHigh[1]; j++)
        {
            for (label a = 0; a < nSub[0]; a++)
            {
                for (label b = 0; b < nSub[1]; b++)
                {
                    const point p
                    (
                        origin_.x() + (i + (a + 0.5)/nSub[0])*delta_.x(),
                        origin_.y() + (j + (b + 0.5)/nSub[1])*delta_.y(),
                        zTop
                    );
                    const scalar w = heatSource.weight
                    (
                        vector(p.x() - position.x(), p.y() - position.y(), 0)
                    );

                    sumWeights += w;

                    if (w > 0)
                    {
                        start.append(p);
                        column.append(labelVector(i, j, kTop));
                        weight.append(w);
                    }
                }
            }
        }
    }

    if (sumWeights <= vSmall)
    {
        return;
    }

    // Each processor traces every nProcs-th ray and records its deposits
    const label nProcs = Pstream::nProcs();
    const label proci = Pstream::myProcNo();

    scalarField absorbed(start.size(), 0);
    DynamicList<label> ray;
    DynamicList<label> cells;
    DynamicList<scalar> powers;

    for (label r = proci; r < start.size(); r += nProcs)
    {
        absorbed[r] = trace
        (
            start[r],
            vector(0, 0, -1),
            column[r],
            power*weight[r]/sumWeights,
            absorption,
            aspectRatio,
            maxReflections,
            cells,
            powers
        );

        while (ray.size() < cells.size())
        {
            ray.append(r);
        }
    }

    // Every processor holds all rays, and adds the deposits in its own cells
    // in the order of the rays
    Pstream::listCombineGather(absorbed, plusEqOp<scalar>());
    Pstream::listCombineScatter(absorbed);

    List<labelList> rays(nProcs);
    List<labelList> rayCells(nProcs);
    List<scalarList> rayPowers(nProcs);
    rays[proci].transfer(ray);
    rayCells[proci].transfer(cells);
    rayPowers[proci].transfer(powers);
    Pstream::gatherList(rays);
    Pstream::scatterList(rays);
    Pstream::gatherList(rayCells);
    Pstream::scatterList(rayCells);
    Pstream::gatherList(rayPowers);
    Pstream::scatterList(rayPowers);

    labelList next(nProcs, 0);
    forAll(absorbed, r)
    {
        absorbedPower += absorbed[r];

        const label tracer = r % nProcs;
        label& i = next[tracer];
        while (i < rays[tracer].size() && rays[tracer][i] == r)
        {
            const label celli = cell_[rayCells[tracer][i]];
            if (celli >= 0)
            {
                qDot[celli] += rayPowers[tracer][i]/mesh_.V()[celli];
            }
            i++;
        }
    }

    reflectedPower = power - absorbedPower;
}


// ************************************************************************* //

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
                Copyright (C) 2026 Oak Ridge National Laboratory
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

Application
    createPowderBed

Description
    Pack spherical powder particles on a plate under a recoater and write
    their centers and radii.

    Each particle is dropped at a random position of the bed and descends,
    sliding over the particles and walls it meets, until it rests on the
    plate or on three contacts that carry its weight. A particle that comes
    to rest with its top above the recoater is swept away. The bed is
    complete when maxRejections particles in a row have been swept away.

    The bed is read from constant/createPowderBedDict: box is the bed, with
    the plate at its lower and the recoater at its upper face; diameter is
    the particle size distribution, given as any OpenFOAM distribution. A
    powder specified by the percentiles D10, D50 and D90 of its volume and
    its sieve range is entered as a cumulative table by volume (Q 3):

    \verbatim
        box         (0 0 0) (1e-3 0.5e-3 100e-6);

        diameter
        {
            type    tabulatedCumulative;
            Q       3;
            distribution
            (
                (15e-6   0)     // sieve minimum
                (22e-6  10)     // D10
                (35e-6  50)     // D50
                (52e-6  90)     // D90
                (63e-6 100)     // sieve maximum
            );
        }

        seed            1;
        maxRejections   1000;
    \endverbatim

    A deep bed reproduces the percentiles. The recoater sweeps the larger
    particles off a bed only a few particles deep, which is then finer than
    the powder supplied.

    The particles are written to constant/powderBed as the list spheres of
    ((centre) radius), which the spheresToCell region of smoothSetFields
    reads. The solid thickness reported is the particle volume per unit area
    of the plate: the thickness of the layer once it is fully dense.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "IOdictionary.H"
#include "distribution.H"
#include "treeBoundBox.H"
#include "labelVector.H"
#include "Tuple2.H"
#include "DynamicList.H"
#include "mathematicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"

    const IOdictionary dict
    (
        IOobject
        (
            "createPowderBedDict",
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const treeBoundBox box(dict.lookup("box"));
    const label seed = dict.lookupOrDefault<label>("seed", 1);
    const label maxRejections =
        dict.lookupOrDefault<label>("maxRejections", 1000);
    const label maxKicks = 200;

    autoPtr<distribution> diameter
    (
        distribution::New
        (
            dimLength,
            dict.subDict("diameter"),
            0,
            randomGenerator::seed(seed)
        )
    );

    randomGenerator rndGen(randomGenerator::seed(seed + 1));

    const scalar rMax = 0.5*diameter->max();

    // Particles, binned by cells of the largest diameter
    DynamicList<point> centres;
    DynamicList<scalar> radii;

    const scalar binSize = 2*rMax;
    const labelVector nBins
    (
        max(label(box.span().x()/binSize), 1),
        max(label(box.span().y()/binSize), 1),
        max(label(box.span().z()/binSize), 1)
    );
    List<DynamicList<label>> bins(nBins.x()*nBins.y()*nBins.z());

    auto bin = [&](const point& p)
    {
        labelVector b;
        for (direction d = 0; d < 3; ++d)
        {
            b[d] =
                min
                (
                    max(label((p[d] - box.min()[d])/binSize), 0),
                    nBins[d] - 1
                );
        }
        return b;
    };

    auto binIndex = [&](const label i, const label j, const label k)
    {
        return (i*nBins.y() + j)*nBins.z() + k;
    };

    // Particles in the bins around a point
    DynamicList<label> near;

    auto findNear = [&](const point& p)
    {
        near.clear();

        const labelVector b(bin(p));

        for
        (
            label i = max(b.x() - 1, 0);
            i <= min(b.x() + 1, nBins.x() - 1);
            ++i
        )
        {
            for
            (
                label j = max(b.y() - 1, 0);
                j <= min(b.y() + 1, nBins.y() - 1);
                ++j
            )
            {
                for
                (
                    label k = max(b.z() - 1, 0);
                    k <= min(b.z() + 1, nBins.z() - 1);
                    ++k
                )
                {
                    near.append(bins[binIndex(i, j, k)]);
                }
            }
        }
    };

    // Move a particle out of the walls, the plate and the particles it
    // overlaps; return its remaining overlap
    auto separate = [&](point& p, const scalar r)
    {
        scalar overlap = 0;

        for (label pass = 0; pass < 50; ++pass)
        {
            overlap = 0;

            for (direction d = 0; d < 2; ++d)
            {
                p[d] = min(max(p[d], box.min()[d] + r), box.max()[d] - r);
            }
            p.z() = max(p.z(), box.min().z() + r);

            findNear(p);

            forAll(near, ni)
            {
                const vector d(p - centres[near[ni]]);
                const scalar gap = mag(d) - r - radii[near[ni]];

                if (gap < 0)
                {
                    p -= gap*d/(mag(d) + vSmall);
                    overlap = max(overlap, -gap);
                }
            }

            if (overlap < 1e-6*r)
            {
                break;
            }
        }

        return overlap;
    };

    // Unit normals of the plate, the walls and the particles in contact
    DynamicList<vector> normals;

    auto findNormals = [&](const point& p, const scalar r)
    {
        normals.clear();

        const scalar tol = 3e-3*r;

        if (p.z() - r - box.min().z() < tol)
        {
            normals.append(vector(0, 0, 1));
        }

        for (direction d = 0; d < 2; ++d)
        {
            vector n(Zero);

            if (p[d] - r - box.min()[d] < tol)
            {
                n[d] = 1;
                normals.append(n);
            }
            else if (box.max()[d] - p[d] - r < tol)
            {
                n[d] = -1;
                normals.append(n);
            }
        }

        findNear(p);

        forAll(near, ni)
        {
            const vector d(p - centres[near[ni]]);

            if (mag(d) - r - radii[near[ni]] < tol)
            {
                normals.append(d/mag(d));
            }
        }
    };

    // The weight is carried by the plate or shared by three contacts
    auto atRest = [&]()
    {
        const vector up(0, 0, 1);

        forAll(normals, i)
        {
            if (normals[i].z() > 1 - rootSmall)
            {
                return true;
            }

            for (label j = i + 1; j < normals.size(); ++j)
            {
                for (label k = j + 1; k < normals.size(); ++k)
                {
                    const scalar det =
                        normals[i] & (normals[j] ^ normals[k]);

                    if
                    (
                        mag(det) > rootSmall
                     && (up & (normals[j] ^ normals[k]))/det > 1e-3
                     && (up & (normals[k] ^ normals[i]))/det > 1e-3
                     && (up & (normals[i] ^ normals[j]))/det > 1e-3
                    )
                    {
                        return true;
                    }
                }
            }
        }

        return false;
    };

    // Direction closest to g that does not enter the contacts
    auto allowed = [&](const vector& g) -> vector
    {
        auto free = [&](const vector& d)
        {
            forAll(normals, i)
            {
                if ((d & normals[i]) < -1e-9)
                {
                    return false;
                }
            }

            return true;
        };

        if (free(g))
        {
            return g;
        }

        // Along one contact or along the line shared by two
        vector best(Zero);

        forAll(normals, i)
        {
            const vector d(g - (g & normals[i])*normals[i]);

            if ((d & g) > (best & g) && free(d))
            {
                best = d;
            }

            for (label j = i + 1; j < normals.size(); ++j)
            {
                const vector t(normals[i] ^ normals[j]);

                if (mag(t) > rootSmall)
                {
                    const vector d((g & t)/magSqr(t)*t);

                    if ((d & g) > (best & g) && free(d))
                    {
                        best = d;
                    }
                }
            }
        }

        return best;
    };

    // Move a particle down the steepest direction its contacts allow until
    // it is at rest
    auto settle = [&](point& p, const scalar r)
    {
        scalar step = 0.1*r;

        for (label nKicks = 0; nKicks < maxKicks; )
        {
            findNormals(p, r);

            if (atRest())
            {
                break;
            }

            vector d(allowed(vector(0, 0, -1)));

            const point p0(p);

            if (mag(d) < 1e-3 || step < 1e-3*r)
            {
                // Leave a balance that does not carry the particle in a
                // random horizontal direction
                const scalar angle =
                    constant::mathematical::twoPi*rndGen.scalar01();

                d = allowed(vector(Foam::cos(angle), Foam::sin(angle), 0));

                p += 0.05*r*d/(mag(d) + vSmall);

                if (separate(p, r) > 1e-6*r)
                {
                    p = p0;
                }

                step = 0.1*r;
                nKicks++;
            }
            else
            {
                p += step*d/mag(d);

                if (separate(p, r) > 1e-6*r || p.z() >= p0.z())
                {
                    p = p0;
                    step *= 0.5;
                }
                else
                {
                    step = min(2*step, 0.1*r);
                }
            }
        }
    };

    scalar volume = 0;
    label nRejected = 0;

    while (nRejected < maxRejections)
    {
        const scalar r = 0.5*diameter->sample();

        if (2*r > cmptMin(box.span()))
        {
            nRejected++;
            continue;
        }

        point p
        (
            box.min().x() + r + rndGen.scalar01()*(box.span().x() - 2*r),
            box.min().y() + r + rndGen.scalar01()*(box.span().y() - 2*r),
            box.max().z() + 2*rMax
        );

        settle(p, r);

        if (p.z() + r > box.max().z())
        {
            nRejected++;
            continue;
        }

        nRejected = 0;

        const labelVector b(bin(p));
        bins[binIndex(b.x(), b.y(), b.z())].append(centres.size());
        centres.append(p);
        radii.append(r);
        volume += 4.0/3.0*constant::mathematical::pi*pow3(r);
    }

    List<Tuple2<point, scalar>> spheres(centres.size());
    scalar top = box.min().z();
    forAll(spheres, i)
    {
        spheres[i] = Tuple2<point, scalar>(centres[i], radii[i]);
        top = max(top, centres[i].z() + radii[i]);
    }

    Info<< "Powder bed: " << spheres.size() << " particles, mean diameter "
        << (spheres.size() ? 2*sum(radii)/spheres.size() : 0)
        << ", packing density " << volume/box.volume()
        << ", height " << top - box.min().z()
        << ", solid thickness " << volume/(box.span().x()*box.span().y())
        << endl;

    IOdictionary powderBed
    (
        IOobject
        (
            "powderBed",
            runTime.constant(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        )
    );
    powderBed.add("spheres", spheres);
    powderBed.regIOobject::write();

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //

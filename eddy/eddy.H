/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Authors: Eirik Fyhn and Hursanay Fyhn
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

Class
    Foam::eddy

Description
    Single eddy used by turbulentSyntheticEddyInletFvPatchVectorField.

\*---------------------------------------------------------------------------*/

#ifndef turbulentSyntheticEddyInletFvPatchVectorField_eddy_H
#define turbulentSyntheticEddyInletFvPatchVectorField_eddy_H

#include "vector.H"
#include "point.H"
#include "tensor.H"

namespace Foam
{

class eddy;

bool operator==(const eddy& a, const eddy& b);
bool operator!=(const eddy& a, const eddy& b);


class eddy
{
    point position0_;
    scalar x_;
    vector sigma_;
    vector alpha_;
    tensor Rpg_;
    scalar c1_;

    // Per-eddy streamwise convection velocity. Set at spawn time. The BC's
    // convectEddies() advances x_ by deltaT*Uconv_ each step.
    scalar Uconv_;

public:

    eddy();

    eddy
    (
        const point& position0,
        scalar x,
        const vector& sigma,
        const vector& alpha,
        const tensor& Rpg,
        scalar c1,
        scalar Uconv
    );


    inline const point& position0() const noexcept;
    inline scalar x() const noexcept;
    inline scalar Uconv() const noexcept;
    inline point position(const vector& n) const;

    inline scalar volume() const;
    inline void move(scalar dx);

    vector uPrime(const point& xp, const vector& n) const;


    friend bool operator==(const eddy& a, const eddy& b)
    {
        return
            a.position0_ == b.position0_
         && a.x_ == b.x_
         && a.sigma_ == b.sigma_
         && a.alpha_ == b.alpha_
         && a.Rpg_ == b.Rpg_
         && a.c1_ == b.c1_
         && a.Uconv_ == b.Uconv_;
    }

    friend bool operator!=(const eddy& a, const eddy& b)
    {
        return !(a == b);
    }
};

} // End namespace Foam

#include "eddyI.H"

#endif

// ************************************************************************* //

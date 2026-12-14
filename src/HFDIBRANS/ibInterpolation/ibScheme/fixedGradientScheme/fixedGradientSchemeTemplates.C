/*---------------------------------------------------------------------------*\
                        _   _ ____ ____ _____ _____ _____ _____ _    _  _____
                       | | | |  __|  _ \_   _|  __ \  __ \  _  \ \  | |/  _  \
  ___  _ __   ___ _ __ | |_| | |_ | | | || | | |_/ / |_/ / |_| |  \ | |  |_|_/
 / _ \| '_ \ / _ \ '_ \|  _  |  _|| | | || | |  __ \  _ ||  _  | \ \| |\___  \
| (_) | |_) |  __/ | | | | | | |  | |/ / | |_| |_/ / | \ \ | | | |\ \ |/ |_|  |
 \___/| .__/ \___|_| |_\_| |_\_|  |___/ \___/\____/|_/  \_|| |_|_| \__|\_____/
      | |                     H ybrid F ictitious D omain - I mmersed B oundary
      |_|                    with R eynolds A veraged N avier S tokes equations
-------------------------------------------------------------------------------
License
    openHFDIBRANS is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License (Version 3) as published
    by the Free Software Foundation.

    openHFDIBRANS is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with openHFDIBRANS. If not, see <http://www.gnu.org/licenses/>.

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

using namespace Foam;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template <typename Type>
Type fixedGradientScheme::interpolateT
(
    List<Type>& phiPs,
    Type& dirichletVal,
    scalar& scale,
    scalar& ds,
    List<intPoint>& intInfo
)
{
    // get interpolation order
    label order = getIntOrder(intInfo);

    // check whether there are enough interpolation points
    if (order == 0)
    {
        // Note (LK): should call the constant interpolation,
        // just dunno how to do it effectively
        return dirichletVal;
    }
    else if (order == 1)
    {
        // value in the interpolation point
        Type phiP1 = phiPs[1];

        // distance between interpolation points
        scalar deltaR = mag(intInfo[1].iPoint_ - intInfo[0].iPoint_);

        // value at the delta = 0
        Type phiS = phiP1 - dirichletVal*deltaR;

        // interpolated value
        return dirichletVal*deltaR + phiS;
    }

    // values in the interpolation points
    Type phiP1 = phiPs[1];
    Type phiP2 = phiPs[2];

    // distance between interpolation points
    scalar deltaR2 = mag(intInfo[2].iPoint_ - intInfo[1].iPoint_);
    scalar deltaR1 = mag(intInfo[1].iPoint_ - intInfo[0].iPoint_);

    // second polynomial coefficient
    Type quadCoeff = phiP1 - phiP2 + dirichletVal*(deltaR2);
    quadCoeff /= (-1*deltaR2*(deltaR2 + 2*deltaR1) + SMALL);

    // value at the delta = 0
    Type phiS = phiP1 - quadCoeff*Foam::sqr(deltaR1) - dirichletVal*deltaR1;

    // interpolated value
    return quadCoeff*Foam::sqr(ds) + dirichletVal*ds + phiS;
}


// ************************************************************************* //

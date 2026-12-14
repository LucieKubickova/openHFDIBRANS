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
Type logarithmicScheme::interpolateT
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

    // value in the interpolation point
    Type phiP1 = phiPs[1] - dirichletVal;

    // distance between interpolation points
    scalar deltaR = mag(intInfo[1].iPoint_ - intInfo[0].iPoint_);

    // compute A-log coefficient:
    // y = A*ln(B*x + C) + D
    // y = A*ln(logScale*x + 1) + dirichletVal
    scalar B = scale;
    scalar C = 1.0;
    Type A = phiP1/Foam::log(B*deltaR + C);

    // interpolated value
    return A*Foam::log(B*ds + C) + dirichletVal;
}


// ************************************************************************* //

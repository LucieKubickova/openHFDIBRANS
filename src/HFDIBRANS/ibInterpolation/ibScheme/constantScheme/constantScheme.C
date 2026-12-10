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

#include "constantScheme.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(constantScheme, 0);
    addToRunTimeSelectionTable(ibScheme, constantScheme, word);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

constantScheme::constantScheme()
:
    ibScheme()
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

constantScheme::~constantScheme()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar constantScheme::interpolate
(
    List<scalar>& phiPs,
    scalar& dirichletVal,
    scalar& scale,
    scalar& ds,
    List<intPoint>& intInfo
)
{
    return interpolateT(phiPs, dirichletVal, scale, ds, intInfo);
}


// ------------------------------------------------------------------------- //

vector constantScheme::interpolate
(
    List<vector>& phiPs,
    vector& dirichletVal,
    scalar& scale,
    scalar& ds,
    List<intPoint>& intInfo
)
{
    return interpolateT(phiPs, dirichletVal, scale, ds, intInfo);
}


// ------------------------------------------------------------------------- //

symmTensor constantScheme::interpolate
(
    List<symmTensor>& phiPs,
    symmTensor& dirichletVal,
    scalar& scale,
    scalar& ds,
    List<intPoint>& intInfo
)
{
    return interpolateT(phiPs, dirichletVal, scale, ds, intInfo);
}


// ------------------------------------------------------------------------- //

tensor constantScheme::interpolate
(
    List<tensor>& phiPs,
    tensor& dirichletVal,
    scalar& scale,
    scalar& ds,
    List<intPoint>& intInfo
)
{
    return interpolateT(phiPs, dirichletVal, scale, ds, intInfo);
}


// ************************************************************************* //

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

#include "incompressibleHFDIBMomentumTransportModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(incompressibleHFDIBMomentumTransportModel, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

incompressibleHFDIBMomentumTransportModel::
incompressibleHFDIBMomentumTransportModel
(
    const geometricOneField&,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi
)
:
    HFDIBmomentumTransportModel
    (
        U,
        alphaRhoPhi,
        phi
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

incompressibleHFDIBMomentumTransportModel::
~incompressibleHFDIBMomentumTransportModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

tmp<volScalarField> incompressibleHFDIBMomentumTransportModel::mu() const
{
    return nu();
}


tmp<scalarField>
incompressibleHFDIBMomentumTransportModel::mu(const label patchi) const
{
    return nu(patchi);
}


tmp<volScalarField> incompressibleHFDIBMomentumTransportModel::mut() const
{
    return nut();
}


tmp<scalarField>
incompressibleHFDIBMomentumTransportModel::mut(const label patchi) const
{
    return nut(patchi);
}


tmp<volScalarField> incompressibleHFDIBMomentumTransportModel::muEff() const
{
    return nuEff();
}


tmp<scalarField>
incompressibleHFDIBMomentumTransportModel::muEff(const label patchi) const
{
    return nuEff(patchi);
}


// ************************************************************************* //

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
    openHFDIBRANS is licensed under the GNU LESSER GENERAL PUBLIC LICENSE
    (LGPL).

    Everyone is permitted to copy and distribute verbatim copies of this
    license document, but changing it is not allowed.

    This version of the GNU Lesser General Public License incorporates the
    terms and conditions of version 3 of the GNU General Public License,
    supplemented by the additional permissions listed below.

    You should have received a copy of the GNU Lesser General Public License
    along with openHFDIBRANS. If not, see
    <http://www.gnu.org/licenses/lgpl.html>.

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

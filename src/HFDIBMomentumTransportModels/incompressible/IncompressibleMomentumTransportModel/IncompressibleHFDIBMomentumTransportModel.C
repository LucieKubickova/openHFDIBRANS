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

#include "IncompressibleHFDIBMomentumTransportModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class TransportModel>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::
IncompressibleHFDIBMomentumTransportModel
(
    const word& type,
    const geometricOneField& alpha,
    const geometricOneField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const TransportModel& transport
)
:
    HFDIBMomentumTransportModel
    <
        geometricOneField,
        geometricOneField,
        incompressibleHFDIBMomentumTransportModel,
        TransportModel
    >
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport
    )
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class TransportModel>
autoPtr<IncompressibleHFDIBMomentumTransportModel<TransportModel>>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::New
(
    const volVectorField& U,
    const surfaceScalarField& phi,
    const TransportModel& transport
)
{
    return autoPtr<IncompressibleHFDIBMomentumTransportModel>
    (
        static_cast<IncompressibleHFDIBMomentumTransportModel*>(
        HFDIBMomentumTransportModel
        <
            geometricOneField,
            geometricOneField,
            incompressibleHFDIBMomentumTransportModel,
            TransportModel
        >::New
        (
            geometricOneField(),
            geometricOneField(),
            U,
            phi,
            phi,
            transport
        ).ptr())
    );
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class TransportModel>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::
~IncompressibleHFDIBMomentumTransportModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class TransportModel>
tmp<volScalarField> IncompressibleHFDIBMomentumTransportModel<TransportModel>::
nu() const
{
    return this->transport_.nu();
}


template<class TransportModel>
tmp<scalarField> IncompressibleHFDIBMomentumTransportModel<TransportModel>::
nu(const label patchi) const
{
    return this->transport_.nu(patchi);
}


// ------------------------------------------------------------------------- //

template<class TransportModel>
tmp<volSymmTensorField>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::devSigma() const
{
    return devTau();
}


// ------------------------------------------------------------------------- //

template<class TransportModel>
tmp<fvVectorMatrix>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::divDevSigma
(
    volVectorField& U
) const
{
    return divDevTau(U);
}


// ------------------------------------------------------------------------- //

template<class TransportModel>
tmp<volSymmTensorField>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::
devTau() const
{
    NotImplemented;

    return devSigma();
}


// ------------------------------------------------------------------------- //

template<class TransportModel>
tmp<fvVectorMatrix>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::
divDevTau
(
    volVectorField& U
) const
{
    NotImplemented;

    return divDevSigma(U);
}


// ------------------------------------------------------------------------- //

template<class TransportModel>
tmp<fvVectorMatrix>
IncompressibleHFDIBMomentumTransportModel<TransportModel>::
divDevTau
(
    const volScalarField& rho,
    volVectorField& U
) const
{
    NotImplemented;

    return divDevSigma(U);
}


// ************************************************************************* //

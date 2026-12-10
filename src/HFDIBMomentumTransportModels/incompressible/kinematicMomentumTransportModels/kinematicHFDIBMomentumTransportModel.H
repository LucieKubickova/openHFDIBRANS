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

Typedef
    Foam::HFDIBMomentumTransportModel

Typedef
    Foam::HFDIBRASModel

Description
    TODO: a description

SourceFiles
    kinematicHFDIBMomentumTransportModel.C
    kinematicHFDIBMomentumTransportModels.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef kinematicHFDIBMomentumTransportModel_H
#define kinematicHFDIBMomentumTransportModel_H

#include "IncompressibleHFDIBMomentumTransportModel.H"
#include "HFDIBLaminarModel.H"
#include "HFDIBRASModel.H"
#include "transportModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    namespace incompressible
    {
        typedef IncompressibleHFDIBMomentumTransportModel<transportModel>
            HFDIBmomentumTransportModel;

        typedef HFDIBLaminarModel<HFDIBmomentumTransportModel>
            HFDIBLaminarModel;
        typedef HFDIBRASModel<HFDIBmomentumTransportModel> HFDIBRASModel;

        template<class BasicIncompressibleHFDIBMomentumTransportModel>
        autoPtr<BasicIncompressibleHFDIBMomentumTransportModel> New
        (
            const volVectorField& U,
            const surfaceScalarField& phi,
            const typename BasicIncompressibleHFDIBMomentumTransportModel::
                transportModel& transport
        );
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "kinematicHFDIBMomentumTransportModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

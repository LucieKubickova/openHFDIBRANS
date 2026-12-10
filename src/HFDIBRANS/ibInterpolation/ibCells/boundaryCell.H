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

Class
    Foam::boundaryCell

Description
    Data of a boundary cell of the immersed boundary: the boundary cell,
    its inner and free-stream neighbour cells with their processors, the
    surface point and normal, and the distances to the surface.

Contributors
    Martin Isoz (2019-*), Martin Kotouč Šourek (2019-*),
    Ondřej Studeník (2020-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef boundaryCell_H
#define boundaryCell_H

#include "label.H"
#include "scalar.H"
#include "vector.H"
#include "point.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class boundaryCell Declaration
\*---------------------------------------------------------------------------*/

struct boundaryCell
{

    // Cell labels

        //- Boundary cell
        label bCell_;

        //- Inner cell
        label iCell_;

        //- First free stream cell
        label fCell1_;

        //- Second free stream cell
        label fCell2_;


    // Processor labels

        //- Inner cell processor
        label iProc_;

        //- Shared face at the proc-proc boundary
        label iFace_;

        //- First free stream cell processor
        label fProc1_;

        //- Second free stream cell processor
        label fProc2_;


    // Interpolation info

        //- Surface normal
        vector sNorm_;

        //- Surface point
        point sPoint_;

        //- First free stream point
        point fPoint1_;

        //- Second free stream point
        point fPoint2_;


    // Distances

        //- Signed distance
        scalar sigma_;

        //- Orthogonal distance
        scalar yOrtho_;

        //- Effective distance
        scalar yEff_;


    // Areas

        //- Area of the solid surface
        scalar sArea_;


    // Constructor

        //- Construct null
        boundaryCell()
        :
            bCell_(0),
            iCell_(0),
            fCell1_(0),
            fCell2_(0),
            iProc_(-1),
            iFace_(-1),
            fProc1_(-1),
            fProc2_(-1),
            sNorm_(vector::zero),
            sPoint_(vector::zero),
            fPoint1_(vector::zero),
            fPoint2_(vector::zero),
            sigma_(0.0),
            yOrtho_(0.0),
            yEff_(0.0),
            sArea_(0.0)
        {}

        //- Construct from components
        boundaryCell
        (
            label bCell,
            label iCell,
            label fCell1,
            label fCell2,
            label iProc,
            label iFace,
            label fProc1,
            label fProc2,
            vector sNorm,
            point sPoint,
            point fPoint1,
            point fPoint2,
            scalar sigma,
            scalar yOrtho,
            scalar yEff,
            scalar sArea
        )
        :
            bCell_(bCell),
            iCell_(iCell),
            fCell1_(fCell1),
            fCell2_(fCell2),
            iProc_(iProc),
            iFace_(iFace),
            fProc1_(fProc1),
            fProc2_(fProc2),
            sNorm_(sNorm),
            sPoint_(sPoint),
            fPoint1_(fPoint1),
            fPoint2_(fPoint2),
            sigma_(sigma),
            yOrtho_(yOrtho),
            yEff_(yEff),
            sArea_(sArea)
        {}


    //- Destructor
    ~boundaryCell()
    {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

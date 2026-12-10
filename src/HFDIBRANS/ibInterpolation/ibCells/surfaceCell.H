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
    Foam::surfaceCell

Description
    Data of a surface cell of the immersed boundary: the surface cell,
    its inner and free-stream neighbour cells with their processors, the
    surface point and normal, and the distances to the surface.

Contributors
    Martin Isoz (2019-*), Martin Kotouč Šourek (2019-*),
    Ondřej Studeník (2020-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef surfaceCell_H
#define surfaceCell_H

#include "label.H"
#include "scalar.H"
#include "vector.H"
#include "point.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class surfaceCell Declaration
\*---------------------------------------------------------------------------*/

struct surfaceCell
{

    // Cell labels

        //- Surface cell
        label sCell_;


    // Distances

        //- Signed distance
        scalar sigma_;

    // Surface information

        //- Surface normal
        vector sNorm_;

        //- Surface point
        point sPoint_;

        //- Surface area
        scalar sArea_;


    // Constructors

        //- Construct null
        surfaceCell()
        :
            sCell_(0),
            sigma_(0.0),
            sNorm_(vector::zero),
            sPoint_(vector::zero),
            sArea_(0.0)
        {}

        //- Construct from components
        surfaceCell
        (
            label sCell,
            scalar sigma,
            vector sNorm,
            point sPoint,
            scalar sArea
        )
        :
            sCell_(sCell),
            sigma_(sigma),
            sNorm_(sNorm),
            sPoint_(sPoint),
            sArea_(sArea)
        {}


    //- Destructor
    ~surfaceCell()
    {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

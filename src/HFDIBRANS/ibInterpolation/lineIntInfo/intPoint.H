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

Class
    Foam::intPoint

Description
    Interpolation point, its position, the cell and processor it lies in, and
    the processor and label of the cell it originates from.

Contributors
    Martin Isoz (2019-*), Martin Kotouč Šourek (2019-*),
    Ondřej Studeník (2020-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef intPoint_H
#define intPoint_H

#include "label.H"
#include "point.H"
#include "Istream.H"
#include "Ostream.H"
#include "token.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class intPoint Declaration
\*---------------------------------------------------------------------------*/


struct intPoint
{
    // Data

        //- Interpolation point
        point iPoint_ = vector::zero;

        //- Cell containing the point
        label iCell_ = 0;

        //- Processor of that cell
        label iProc_ = -1;

        //- Processor of the cell of origin
        label oProc_ = -1;

        //- Label of the cell of origin
        label oLabel_ = -1;


    // Constructors

        //- Construct null
        intPoint()
        :
            iPoint_(vector::zero),
            iCell_(0),
            iProc_(-1),
            oProc_(-1),
            oLabel_(-1)
        {}

        //- Construct from components
        intPoint
        (
            point iPoint,
            label iCell,
            label iProc,
            label oProc,
            label oLabel
        )
        :
            iPoint_(iPoint),
            iCell_(iCell),
            iProc_(iProc),
            oProc_(oProc),
            oLabel_(oLabel)
        {}

    //- Destructor
    ~intPoint()
    {}

    // Friend operators


        friend bool operator==(const intPoint& aP, const intPoint& bP)
        {
            bool equal =
            (
                aP.iPoint_ == bP.iPoint_
             && aP.iCell_ == bP.iCell_
             && aP.iProc_ == bP.iProc_
             && aP.oProc_ == bP.oProc_
             && aP.oLabel_ == bP.oLabel_
            );

            return equal;
        }

        friend bool operator!=(const intPoint& aP, const intPoint& bP)
        {
            return !(aP == bP);
        }


    // IOstream Operators

        friend Istream& operator>>(Istream& is, intPoint& iP)
        {
            is  >> iP.iPoint_ >> iP.iCell_ >> iP.iProc_ >> iP.oProc_
                >> iP.oLabel_;

            return is;
        }

        friend Ostream& operator<<(Ostream& os, const intPoint& iP)
        {
            os  << iP.iPoint_ << token::SPACE
                << iP.iCell_ << token::SPACE
                << iP.iProc_ << token::SPACE
                << iP.oProc_ << token::SPACE
                << iP.oLabel_;

            return os;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

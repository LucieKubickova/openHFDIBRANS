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
    Foam::lineIntInfo

Description
    class for interpolation

SourceFiles
    lineIntInfo.C

Contributors
    Martin Isoz (2019-*), Martin Kotouč Šourek (2019-*),
    Ondřej Studeník (2020-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef lineIntInfo_H
#define lineIntInfo_H

#include "ibMesh.H"
#include "intPoint.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class lineIntInfo Declaration
\*---------------------------------------------------------------------------*/

class lineIntInfo
{

private:

        typedef DynamicList<label> DynamicLabelList;
        typedef DynamicList<scalar> DynamicScalarList;
        typedef DynamicList<vector> DynamicVectorList;
        typedef DynamicList<point> DynamicPointList;

    // Private Data

         //- Points used for interp.
        autoPtr<List<List<intPoint>>> intPointsPtr_;

    // Private Member Funtions

        intPoint  findIntPoint
        (
            intPoint& fromP,
            point& endP
        );

        void correctIntPoint
        (
            point ibPoint,
            intPoint& cPoint
        );

        void sendAndRecvIntPoints
        (
            List<DynamicList<point>>& ibPointsToSend,
            List<DynamicList<vector>>& ibNormalsToSend,
            List<DynamicList<intPoint>>& intPointsToSend,
            List<DynamicList<point>>& ibPointsRecv,
            List<DynamicList<vector>>& ibNormalsRecv,
            List<DynamicList<intPoint>>& intPointsRecv
        );

        void returnSolvedIntPoints
        (
            List<DynamicList<intPoint>>& intPointsToCont,
            List<DynamicList<intPoint>>& intPointsRecv,
            List<DynamicList<intPoint>>& intPointsSolved
        );


protected:

    // Protected Data

        // mesh reference
        const Foam::fvMesh& mesh_;
        ibMesh& ibMesh_;

        // lists
        List<label> ibCells_;
        List<point> ibPoints_;
        List<vector> ibNormals_;
        bool correctIntPoints_;


public:

    // Constructors

        //- Construct from components
        lineIntInfo
        (
            const fvMesh& mesh,
            ibMesh& ibMesh,
            List<label> ibCells,
            List<point> ibPoints,
            List<vector> ibNormals,
            bool correctIntPoints
        );

    //- Destructor
    ~lineIntInfo();

    // Member Functions

        void setIntpInfo();

        void resetIntpInfo(label newSize)
        {
            intPointsPtr_.reset(new List<List<intPoint>>(newSize));
        }

        List<List<intPoint>>& getIntPoints()
        {
            return intPointsPtr_();
        }

        const List<List<intPoint>>& getIntPoints() const
        {
            return intPointsPtr_();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

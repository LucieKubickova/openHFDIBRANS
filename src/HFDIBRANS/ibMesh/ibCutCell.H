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
    Foam::ibCutCell

Description
    cutCell class to be used for hfdibRANS turbulence models

SourceFiles
    ibCutCell.C

Contributors
    Martin Isoz (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef ibCutCell_H
#define ibCutCell_H

#include "fvMesh.H"
#include "List.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class ibCutCell Declaration
\*---------------------------------------------------------------------------*/

class ibCutCell
{

private:

    // Private Data

        const fvMesh& mesh_;

        const vector& surfNorm_;
        const point& surfPoint_;
        const cell& inCell_;


        //~ DynamicList<point> v_;
        DynamicList<DynamicList<point>> v_;


        //~ faceList faces_;
        //~ DynamicList<List<label>> faces_;
        DynamicList<DynamicList<point>> faces_;
        List<vector> faceCentres_;
        List<vector> faceAreas_;

        //- Cut cell centre
        vector C_;
        //- Cut cell volume
        scalar V_;
        //- Input cell centre
        vector CIn_;
        //- Input cell volume
        scalar VIn_;

        //- Cut cell type
        label type_;
        //- Number of cut faces
        label nCutFaces_;

    // Private member Functions

        void makeFaces(const List<point>& vertices);

        void makeCellCentreAndVol();
        void makeFaceCentresAndAreas();

        void syncNormals();


public:

    // Contructors

        //- Contruct from components
        ibCutCell(
            const fvMesh& mesh,
            const vector& surfNorm,
            const point& surfPoint,
            const cell& inCell
        );

    //- Destructor
    ~ibCutCell();

    // Member Functions

    // Access

        vector C(){return C_;};
        scalar V(){return V_;};
        vector S(){return surfPoint_;};

        vector CIn(){return CIn_;};
        scalar VIn(){return VIn_;};

        List<vector> Sf(){return faceAreas_;};
        vector Ss(){return surfNorm_;};
        DynamicList<DynamicList<point>> faces(){return faces_;};
        label status(){return type_;};

    List<vector> n();

    //- Calculates the orthogonal distance from C() to the wall
    scalar yOrtho();

    //- Calculates half the distance from S() to the opposite face
    scalar yOrthoEst();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

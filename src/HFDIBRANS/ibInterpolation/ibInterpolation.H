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
    Foam::ibInterpolation

Description
    implementation of the HFDIB method (Municchi and Radl, 2016) in OpenFOAM
    extended by connection with RAS turbulence modeling approach and
    wall functions (Kubickova and Isoz, 2023)

SourceFiles
    ibInterpolation.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef ibInterpolation_H
#define ibInterpolation_H

#include "label.H"
#include "labelField.H"
#include "scalar.H"
#include "volFields.H"
#include "List.H"
#include "DynamicList.H"
#include "autoPtr.H"
#include "IOdictionary.H"
#include "fvMesh.H"
#include "dictionary.H"
#include "IOdictionary.H"
#include "ITstream.H"

#include "ibScheme.H"
#include "constantScheme.H"
#include "linearScheme.H"
#include "quadraticScheme.H"
#include "logarithmicScheme.H"
#include "fixedGradientScheme.H"
#include "zeroGradientScheme.H"

#include "lineIntInfo.H"
#include "boundaryCell.H"
#include "surfaceCell.H"
#include "ibCutCell.H"

#define ORDER 2

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class ibInterpolation Declaration
\*---------------------------------------------------------------------------*/

class ibInterpolation
{

private:

    // Private Data

        // mesh related parameters
        const fvMesh& mesh_;
        ibMesh& ibMesh_;
        scalar VAve_;

        // lambda related things
        const volScalarField& body_;
        volVectorField surfNorm_;
        scalar thrSurf_;
        scalar intSpan_;

        // options
        word boundarySearch_;
        //~ word stlName_;
        bool excludeWalls_;
        word excludePatch_;
        bool readSurfNorm_;
        bool aveYOrtho_;
        bool totalYOrthoAve_;
        scalar aveCoeff_;
        label nAveYOrtho_;
        //~ bool averageV_;
        //~ bool readL_;
        //~ scalar valueL_;
        scalar innerThres_; // LK: experimental
        bool sdBasedLambda_;
        bool correctIntPoints_;
        //~ word surfAreaType_;
        bool yFromCutEdges_; // LK: experimental
        scalar intDistRelax_;

        // saves
        volScalarField iProci_;
        volScalarField sigmai_;
        volScalarField yOrthoi_;
        volScalarField yEffi_;

        // references to shared data
        List<DynamicList<boundaryCell>>& boundaryCells_;
        List<DynamicList<surfaceCell>>& surfaceCells_;
        List<DynamicList<label>>& internalCells_;
        labelField& isBoundaryCell_;

        // interpolation info lists
        autoPtr<lineIntInfo> lineIntInfoBoundary_;
        autoPtr<lineIntInfo> lineIntInfoSurface_;

        // dictionaries
        IOdictionary HFDIBDEMDict_;
        IOdictionary fvSchemes_;
        dictionary HFDIBInnerSchemes_;

    // Private Member Functions

        //- Choose interpolation function
        autoPtr<ibScheme> chosenInterpFunc(word name);


public:

    // Constructors

        //- Construct from components
        ibInterpolation
        (
            const fvMesh& mesh,
            ibMesh& ibMesh,
            const volScalarField& body,
            List<DynamicList<boundaryCell>>& boundaryCells,
            List<DynamicList<surfaceCell>>& surfaceCells,
            List<DynamicList<label>>& internalCells,
            labelField& isBoundaryCell
        );

    //- Destructor
    ~ibInterpolation();

    // Member Functions

        // Interpolation approaches

        //- Outer interpolation
        template <typename Type, typename volTypeField>
        void outerInterp
        (
            ITstream& ibSchemeName,
            volTypeField& phi,
            volTypeField& phii,
            List<Type>& dirichletVals,
            List<scalar>& scales
        );

        //- Lambda based interpolation
        template <typename Type, typename volTypeField>
        void lambdaBasedInterp
        (
            ITstream& ibSchemeName,
            volTypeField& phi,
            volTypeField& phii,
            List<Type>& dirichletVals,
            List<scalar>& scales
        );

        //- Switched, decision based on local yPlus value
        template <typename Type, typename volTypeField>
        void switchedInterp
        (
            ITstream& ibSchemeName,
            volTypeField& phi,
            volTypeField& phii,
            List<Type>& dirichletVals,
            List<scalar>& scales,
            volScalarField& yPlusi,
            scalar yPlusLam
        );

        //- Outer or inner interpolation, decision based on local yPlus value
        template <typename Type, typename volTypeField>
        void outerInnerInterp
        (
            ITstream& ibSchemeName,
            volTypeField& phi,
            volTypeField& phii,
            List<Type>& dirichletVals,
            List<scalar>& scales,
            volScalarField& yPlusi,
            scalar yPlusLam
        );

        //- Inner interpolation
        template <typename Type, typename volTypeField>
        void innerInterp
        (
            ITstream& ibSchemeName,
            volTypeField& phi,
            volTypeField& phii,
            List<Type>& dirichletVals,
            List<scalar>& scales,
            volScalarField& yPlusi,
            scalar yPlusLam
        );

        // TODO: blended interpolation

    //- Interpolate to interpolation points
    template <typename Type, typename volTypeField>
    void interpolateToIntPoints
    (
        volTypeField& phi,
        interpolation<Type>& interpPhi,
        List<List<intPoint>>& intInfos,
        List<List<Type>>& phiInIntPoints
    );

    // Identification

        void findBoundaryCells();
        void findSurfaceCells();

    // Auxiliar functions

        void findNeighborInBody
        (
            label& cellI,
            scalar threshold,
            label& iCell,
            label& iFace,
            label& iProc,
            bool& isBoundary
        );
        //~ label getFaceInDir(label cellI, vector dir);
        //~ label getEdgeInDir(label faceI, label cellI, vector dir);
        //~ label getVertInDir(label edgeI, label cellI, vector dir);

    // Surface creation

        void setUpSurface(volScalarField& surface, scalar boundaryVal);
        void setLambdaBasedSurface
        (
            volScalarField& surface,
            scalar boundaryVal
        );
        void setOnlyInnerSurface(volScalarField& surface, scalar boundaryVal);
        void setOnlyBoundarySurface
        (
            volScalarField& surface,
            scalar boundaryVal
        );
        void updateSwitchSurface
        (
            volScalarField& surface,
            volScalarField& yPlusi,
            scalar yPlusLam
        );
        // TODO: blended surface

    //- Surface correction
    void correctSurfaceByNormal
    (
        volSymmTensorField& normSurface,
        volScalarField& surface,
        scalar bodyOnLimit
    );

    // Surface distance calculation

        void calculateBoundaryDist();
        void calculateSurfaceDist();

    //- Correct distance from surface
    void correctYInBoundaryCells(volScalarField& y, bool useYEff);

    //- Post processing of distance
    //~ scalar getCellSize(label cellI);
    void postProcessYOrtho();

    //- Calculate interpolation points
    void calculateInterpolationPoints();

    // Surface calculations

        void calculateSurfNorm();
        void calculateSurfArea();

    // Work with stl file
    //~ void getClosestPointAndNormal(const point& startPoint, const vector& span, point& closestPoint, vector& normal);
    //~ scalar createCutCellAndSurface(label cellI, vector& normal, point& surfPoint);
    //~ scalar calculateTriangleArea(point p0, point p1, point p2);
    //~ void createCutCellAndCenter(label cellI, vector& surfNorm, point& surfPoint);

    // Save

        void saveInterpolationInfo(word outDir, word fileName);
        void saveBoundaryCells();
        void saveSurfaceCells();
        void saveCellSet(List<label>& listToSave, word fileName);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "ibInterpolationTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    Foam::ibDirichletBCs

Description
    implementation of the HFDIB method (Municchi and Radl, 2016) in OpenFOAM
    extended by connection with RAS turbulence modeling approach and
    wall functions (Kubickova and Isoz, 2023)

SourceFiles
    ibDirichletBCs.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef ibDirichletBCs_H
#define ibDirichletBCs_H

#include "nearWallDist.H"

#include "ibMesh.H"
#include "boundaryCell.H"
#include "surfaceCell.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class ibDirichletBCs Declaration
\*---------------------------------------------------------------------------*/

class ibDirichletBCs
{

private:

    // Private Data

        // mesh related parameters
        const fvMesh& mesh_;
        ibMesh& ibMesh_;

        // lambda related things
        const volScalarField& body_;
        scalar thrSurf_;
        bool useYEff_;
        word uTauType_;
        scalar uTauCoeff_;

        // fields
        List<List<scalar>> nutAtIB_;
        List<List<scalar>> kAtIB_;
        List<List<scalar>> uTauAtIB_;

        // references to shared data
        List<DynamicList<boundaryCell>>& boundaryCells_;
        List<DynamicList<surfaceCell>>& surfaceCells_;
        labelField& isBoundaryCell_;

        // dictionaries
        IOdictionary turbulenceProperties_;
        IOdictionary transportProperties_;
        IOdictionary HFDIBDEMDict_;
        IOdictionary fvSchemes_;
        dictionary HFDIBBCsDict_;

        // simulation type
        word simulationType_;

        // saves
        volScalarField yPlusi_;
        volScalarField uTaui_;
        volScalarField nuti_;

        // boundary conditions
        word UBC_;
        word TBC_;

        // RAS wall function names
        word nutWF_;
        word alphatWF_;
        word kWF_;
        word omegaWF_;
        word epsilonWF_;

        // RAS parameters
        const scalar kappa_;
        const scalar E_;
        const scalar Prt_;
        const scalar Cmu_;
        const scalar Ceps2_;
        const scalar beta1_;
        scalar Cmu75_;
        scalar Cmu25_;
        scalar Cmu5_;
        scalar yPlusLam_;

    // Private Member Functions

        void calcYPlusLam();
        scalar yPlusTherm
        (
            const scalar P,
            const scalar Prat
        ) const;

        scalar ibZero(scalar dummy)
        {
            return 0.0;
        }

        vector ibZero(vector dummy)
        {
            return vector::zero;
        }

        scalar ibOne(scalar dummy)
        {
            return 1.0;
        }

        vector ibOne(vector dummy)
        {
            return vector::one;
        }


public:

    // Constructors

        //- Construct from components
        ibDirichletBCs
        (
            const fvMesh& mesh,
            ibMesh& ibMesh,
            const volScalarField& body,
            List<DynamicList<boundaryCell>>& boundaryCells,
            List<DynamicList<surfaceCell>>& surfaceCells,
            labelField& isBoundaryCell
        );

    //- Destructor
    ~ibDirichletBCs();

    // Member functons

        //- Set size to list
        void setSizeToLists();

        //- Velocity boundary condition
        void UAtIB(List<vector>& UIB, volVectorField& U, vector& UIn);

        //- Scalar boundary condition
        void TAtIB(List<scalar>& TIB, volScalarField& T, scalar& TIn);

        //- Calculate friction velocity
        void updateUTauAtIB(volScalarField& k);

        //- Correct nut at the immersed boundary
        void nutAtIB(volScalarField& k, volScalarField& nu);

        //- Correct alphat at the immersed boundary
        void correctAlphatAtIB
        (
            List<scalar>& alphatIB, const volScalarField& nu
        );

        //- Turbulence fields boundary conditions
        void kAtIB
        (
            List<scalar>& kIB,
            volScalarField& k,
            volScalarField& nu
        );

        void omegaGAtIB
        (
            List<scalar>& omegaIB,
            List<scalar>& GIB,
            volScalarField::Internal& G,
            const volVectorField& U,
            volScalarField& k,
            volScalarField& nu
        );

        void epsilonGAtIB
        (
            List<scalar>& epsilonIB,
            List<scalar>& GIB,
            volScalarField::Internal& G,
            const volVectorField& U,
            volScalarField& k,
            volScalarField& nu
        );

        //- Return the immersed yPlus field
        volScalarField& getYPlusi()
        {
            return yPlusi_;
        }

        //- Return the yPlusLam
        scalar getYPlusLam()
        {
            return yPlusLam_;
        }

        //- Return E coefficient
        scalar getE()
        {
            return E_;
        }

        //- Get nut at immersed boundary
        List<List<scalar>>& getNutAtIB()
        {
            return nutAtIB_;
        }

        //- Get k at immersed boundary
        List<List<scalar>>& getKAtIB()
        {
            return kAtIB_;
        }

        //- Wall shear stress
        void calculateWallShearStress
        (
            volVectorField& tauw,
            const volVectorField& U,
            const volScalarField& nu
        );

        //- Forces
        void calculateForces
        (
            volVectorField& fN,
            volVectorField& fT,
            volVectorField& tauw,
            const volScalarField& p,
            dictionary forceDict
        );
        void calculateForceCoeffs
        (
            scalar& Cl,
            scalar& Cd,
            volVectorField& fN,
            volVectorField& fT,
            dictionary forceDict
        );

        //- Get functions
        volScalarField& getNuti()
        {
            return nuti_;
        }

        volScalarField& getUTaui()
        {
            return uTaui_;
        }

        //- Save
        void saveUTau();

        //- Surface gradient
        void snGradUAtIB
        (
            const volVectorField& U,
            List<DynamicList<vector>>& snGradU
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

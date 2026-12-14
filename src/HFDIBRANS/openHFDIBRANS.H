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
    Foam::openHFDIBRANS

Description
    implementation of the HFDIB method (Municchi and Radl, 2016) in OpenFOAM
    extended by connection with RAS turbulence modeling approach and
    wall functions (Kubickova and Isoz, 2023)

SourceFiles
    openHFDIBRANS.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef openHFDIBRANS_H
#define openHFDIBRANS_H

#include "ibInterpolation.H"
#include "ibDirichletBCs.H"

#define ORDER 2

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class openHFDIBRANS Declaration
\*---------------------------------------------------------------------------*/

class openHFDIBRANS
{

private:

    // Private Data

        // mesh related parameters
        const fvMesh& mesh_;

        // lambda related
        volScalarField& body_;
        scalar thrSurf_;

        // dictionaries
        IOdictionary HFDIBDEMDict_;
        IOdictionary fvSchemes_;
        dictionary HFDIBOuterSchemes_;

        // lists of cells relevant to imposed fields
        List<DynamicList<boundaryCell>> boundaryCells_;
        List<DynamicList<surfaceCell>> surfaceCells_;
        List<DynamicList<label>> internalCells_;
        labelField isBoundaryCell_;

        // mesh class with auxiliar functions
        autoPtr<ibMesh> ibMesh_;

        // interpolation class
        autoPtr<ibInterpolation> ibInterpolation_;

        // wall functions class
        autoPtr<ibDirichletBCs> ibDirichletBCs_;

        // properties of the solid
        bool solveTInSolid_;
        scalar alphaInSolid_;
        scalar cpInSolid_;
        scalar rhoInSolid_;

        // options
        bool save_;
        bool cpDisToInner_;
        bool scaleDisG_;
        bool scaleG_;
        scalar scaleCoeff_;
        scalar scaleCoeffG_;
        bool useYEff_;
        bool assignNut_;

        // save
        word outDir_;


public:

    // Constructors

        //- Construct from components
        openHFDIBRANS(const fvMesh& mesh, volScalarField& body);

    // Destructor
    ~openHFDIBRANS();

    // Memeber Functions

        // Compute imposed fields
        void computeUi
        (
            volVectorField& U,
            volVectorField& Ui,
            word surfType,
            vector UIn,
            scalar boundaryVal
        );
        void computeKi
        (
            volScalarField& k,
            volScalarField& ki,
            volScalarField& nu,
            scalar boundaryVal
        );
        void computeTi
        (
            volScalarField& T,
            volScalarField& Ti,
            word surfType,
            scalar TIn,
            scalar boundaryVal
        );

        // Update friction velocity
        void updateUTau(volScalarField& k);

        // Correct values
        void correctNut
        (
            volScalarField& nut,
            volScalarField& k,
            volScalarField& nu
        );
        void correctAlphat
        (
            volScalarField& alphat,
            const volScalarField& nu,
            volScalarField& surface
        );
        void correctOmegaG
        (
            volScalarField& omega,
            volScalarField::Internal& G,
            const volVectorField& U,
            volScalarField& k,
            volScalarField& nu,
            volScalarField& surface
        );
        void correctEpsilonG
        (
            volScalarField& epsilon,
            volScalarField::Internal& G,
            const volVectorField& U,
            volScalarField& k,
            volScalarField& nu,
            volScalarField& surface
        );

        // Set values inside solid
        void setScalarInSolid
        (
            volScalarField& phi,
            scalar value,
            scalar threshold = 0.5
        );
        void correctAlphaInSolid(volScalarField& alpha);
        void correctKappaInSolid(volScalarField& kappa, volScalarField& alpha);

        // Create and return surface field
        void createBaseSurface
        (
            volScalarField& surface,
            word surfType,
            scalar boundaryValue
        );
        void updateSurface
        (
            volScalarField& surface,
            word surfType,
            scalar boundaryValue
        );
        void correctSurfaceByNormal
        (
            volSymmTensorField& normSurface,
            volScalarField& surface,
            scalar bodyOnLimit
        );
        void calculateSurfaceArea();

        // Calculations
        void calculateWallShearStress
        (
            volVectorField& tauw,
            const volVectorField& U,
            const volScalarField& nu
        );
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

        // Correct y for blending functions in kOmegaSST
        void correctY(volScalarField& y, bool recreate);

        // Bound fields
        void bound(volScalarField& phi, dimensionedScalar& phiMin);

        // Access

            volScalarField& getNuti()
            {
                return ibDirichletBCs_->getNuti();
            }

            volScalarField& getUTaui()
            {
                return ibDirichletBCs_->getUTaui();
            }

            volScalarField& getLambda() const
            {
                return body_;
            }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

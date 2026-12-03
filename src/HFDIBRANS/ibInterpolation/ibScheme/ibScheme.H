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
    Foam::ibScheme

Description
    implementation of the HFDIB method (Municchi and Radl, 2016) in OpenFOAM
    extended by connection with RAS turbulence modeling approach and
    wall functions (Kubickova and Isoz, 2023)

SourceFiles
    ibScheme.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef ibScheme_H
#define ibScheme_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "List.H"
#include "scalar.H"
#include "vector.H"
#include "symmTensor.H"
#include "tensor.H"

#include "intPoint.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class ibScheme Declaration
\*---------------------------------------------------------------------------*/

class ibScheme
{

public:

    //- Runtime type information
    TypeName("ibScheme")


    // Declate runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            ibScheme,
            word,
            (),
            ()
        )

    // Constructors

        //- Construct null
        ibScheme();


    // Selectors

        //- Return a reference to the selected interpolation scheme
        static autoPtr<ibScheme> New(const word& schemeName);


    //- Destructor
    virtual ~ibScheme();


    // Member Functions

        //- Get interpolation order
        label getIntOrder(List<intPoint>& intPoints);


        //- Interpolate a scalar
        virtual scalar interpolate
        (
            List<scalar>& phiPs,
            scalar& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        ) = 0;

        //- Interpolate a vector
        virtual vector interpolate
        (
            List<vector>& phiPs,
            vector& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        ) = 0;

        //- Interpolate a symmTensor
        virtual symmTensor interpolate
        (
            List<symmTensor>& phiPs,
            symmTensor& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        ) = 0;

        //- Interpolate a tensor
        virtual tensor interpolate
        (
            List<tensor>& phiPs,
            tensor& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        ) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

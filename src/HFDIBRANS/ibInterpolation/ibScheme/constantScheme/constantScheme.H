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
    Foam::constantScheme

Description
    Zero-th order interpolation scheme. The value in the immersed boundary cell
    is set to the Dirichlet boundary value.

SourceFiles
    constantScheme.C
    constantSchemeTemplates.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef constantScheme_H
#define constantScheme_H

#include "ibScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class constantScheme Declaration
\*---------------------------------------------------------------------------*/

class constantScheme
:
    public ibScheme
{

private:

    // Private Member Functions

        //- Interpolate a value of any type
        template <typename Type>
        Type interpolateT
        (
            List<Type>& phiPs,
            Type& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        );


public:

    //- Runtime type information
    TypeName("constant")


    // Constructors

        //- Construct null
        constantScheme();


    //- Destructor
    virtual ~constantScheme();


    // Member Functions

        //- Interpolate a scalar
        virtual scalar interpolate
        (
            List<scalar>& phiPs,
            scalar& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        );

        //- Interpolate a vector
        virtual vector interpolate
        (
            List<vector>& phiPs,
            vector& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        );

        //- Interpolate a symmTensor
        virtual symmTensor interpolate
        (
            List<symmTensor>& phiPs,
            symmTensor& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        );

        //- Interpolate a tensor
        virtual tensor interpolate
        (
            List<tensor>& phiPs,
            tensor& dirichletVal,
            scalar& scale,
            scalar& ds,
            List<intPoint>& intInfo
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "constantSchemeTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

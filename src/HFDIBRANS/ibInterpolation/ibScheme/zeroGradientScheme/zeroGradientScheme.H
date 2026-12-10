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
    Foam::zeroGradientScheme

Description
    TODO: a description

SourceFiles
    zeroGradientScheme.C
    zeroGradientSchemeTemplates.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#ifndef zeroGradientScheme_H
#define zeroGradientScheme_H

#include "ibScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class zeroGradientScheme Declaration
\*---------------------------------------------------------------------------*/

class zeroGradientScheme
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
    TypeName("zeroGradient")


    // Constructors

        //- Construct null
        zeroGradientScheme();


    //- Destructor
    virtual ~zeroGradientScheme();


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
    #include "zeroGradientSchemeTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

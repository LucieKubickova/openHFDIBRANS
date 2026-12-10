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
    Foam::nonConvexBody

Description
    Class for the generation of a lambda field based on an STL file of a
    non-convex body.

SourceFiles
    nonConvexBody.C

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*),
    Vít Večerník (2026-*)

\*---------------------------------------------------------------------------*/

#ifndef nonConvexBody_H
#define nonConvexBody_H

#include "stlModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class nonConvexBody Declaration
\*---------------------------------------------------------------------------*/

class nonConvexBody
:
    public stlModel
{

private:

    typedef DynamicList<label> DynamicLabelList;

    // Private Data

        //- Bounding box
        vector minBbox_;
        vector maxBbox_;

    // Private Member Functions

        //- Find cells inside boundary box
        labelList findBboxCells
        (
            label cellToCheck,
            bool& isInsideBB,
            List<DynamicLabelList>& bBoxCells,
            Field<label>& visited
        );


public:

    // Constructors

        //- Construct from components
        nonConvexBody
        (
            const fvMesh& mesh,
            scalar thrSurf,
            scalar intSpan,
            bool sdBasedLambda,
            autoPtr<triSurfaceMesh>& triSurfMesh,
            autoPtr<triSurfaceSearch>& triSurfSearch
        );


    //- Destructor
    virtual ~nonConvexBody();


    // Member Functions

        //- Generate the lambda field based on an STL
        virtual void generateLambda(volScalarField& lambda) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

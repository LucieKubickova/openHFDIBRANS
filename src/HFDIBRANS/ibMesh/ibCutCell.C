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

InNamespace
    Foam

Description
    cutCell class to be used for hfdibRANS turbulence models

Contributors
    Martin Isoz (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#include "ibCutCell.H"
#include "ListOps.H"

#include "HFDIBDebug.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void ibCutCell::makeCellCentreAndVol()
{
    if (type_ != 0)
    {
        return;
    };

    const DynamicList<DynamicList<point>>& cFaces = faces_;

    // Restart wrong data
    C_ *= 0.0;
    V_ *= 0.0;

    // Estimate the cell centre and bounding box using the face centres
    vector cEst(Zero);
    forAll(cFaces, facei)
    {
        const point& fc = faceCentres_[facei];
        cEst += fc;
    }
    cEst /= cFaces.size();

    // Sum up the face-pyramid contributions
    forAll(cFaces, facei)
    {
        // Calculate 3* the face-pyramid volume
        scalar pyr3Vol = mag(faceAreas_[facei] & (faceCentres_[facei] - cEst));

        // Accumulate face-pyramid volume
        V_ += pyr3Vol;

        // Calculate the face-pyramid centre
        const vector pCtr = (3.0/4.0)*faceCentres_[facei] + (1.0/4.0)*cEst;

        // Accumulate volume-weighted face-pyramid centre
        C_ += pyr3Vol*pCtr;
    }

    // Average the accumulated quantities
    if (mag(V_) > VSMALL)
    {
        point cc = C_/V_;
        C_ = cc;
    }
    else
    {
        C_ = cEst;
    }

    V_ *= (1.0/3.0);
}


// ------------------------------------------------------------------------- //

void ibCutCell::makeFaceCentresAndAreas()
{
    if (type_ != 0)
    {
        return;
    };

    faceAreas_.setSize(faces_.size());
    faceCentres_.setSize(faces_.size());

    forAll(faces_, facei)
    {
        // const face& f = faces_[facei];
        const DynamicList<point>& f = faces_[facei];
        const label nPoints = f.size();

        // If the face is a triangle, do a direct calculation for efficiency
        // and to avoid round-off error-related problems
        if (nPoints == 3)
        {
            faceCentres_[facei] = (1.0/3.0)*(f[0] + f[1] + f[2]);
            faceAreas_[facei] = 0.5*((f[1] - f[0]) ^ (f[2] - f[0]));
        }
        else
        {
            vector sumN = Zero;
            scalar sumA = Zero;
            vector sumAc = Zero;

            vector fCentre = f[0];
            for (label pi = 1; pi < nPoints; ++pi)
            {
                fCentre += vector(f[pi]);
            }
            fCentre /= nPoints;

            for (label pi = 0; pi < nPoints; ++pi)
            {
                const vector thisPoint(f[pi]);
                const vector nextPoint(f[(pi + 1) % nPoints]);

                vector c = thisPoint + nextPoint + fCentre;
                vector n = (nextPoint - thisPoint) ^ (fCentre - thisPoint);
                scalar a = mag(n);

                sumN += n;
                sumA += a;
                sumAc += a*c;
            }

            if (sumA < ROOTVSMALL)
            {
                faceCentres_[facei] = fCentre;
                faceAreas_[facei] = Zero;
            }
            else
            {
                faceCentres_[facei] = (1.0/3.0)*sumAc/sumA;
                faceAreas_[facei] = 0.5*sumN;
            }
        }
    }
}


// ------------------------------------------------------------------------- //

void ibCutCell::syncNormals()
{
    if (type_ != 0)
    {
        return;
    };

    const DynamicList<DynamicList<point>>& cFaces = faces_;

    vector C(C_);

    forAll(cFaces, facei)
    {
        const point& fc = faceCentres_[facei];
        vector d(fc - C);

        vector surfNorm = faceAreas_[facei]/(mag(faceAreas_[facei]) + VSMALL);
        if ((d/(mag(d) + VSMALL) & surfNorm) < -SMALL)
        {
            faceAreas_[facei] *= -1.0;
        };
    }

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

ibCutCell::ibCutCell
(
    const fvMesh& mesh,
    const vector& surfNorm,
    const point& surfPoint,
    const cell& inCell
)
:
    mesh_(mesh),
    surfNorm_(surfNorm),
    surfPoint_(surfPoint),
    inCell_(inCell),
    type_(-2),
    nCutFaces_(0)
{
    CIn_ = inCell_.centre(mesh_.points(),mesh_.faces());
    VIn_ = inCell_.mag(mesh_.points(),mesh_.faces());
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

ibCutCell::~ibCutCell()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

scalar ibCutCell::yOrtho()
{
    const labelList& inLabels(inCell_.labels(mesh_.faces()));
    const List<point>& inPts(inCell_.points(mesh_.faces(), mesh_.points()));
    const edgeList& inEdges(inCell_.edges(mesh_.faces()));

    label nPoints(inLabels.size());

    boolList isIn(nPoints, true);
    label nVertsOut(0);
    forAll(isIn, bi)
    {
        if (not (((inPts[bi] - surfPoint_) & surfNorm_) < -SMALL))
        {
            isIn[bi] = false;
            nVertsOut += 1;
        }
    }

    if (nVertsOut == 0)
    {
        type_ = -1;
        V_ = VIn_;
        C_ = CIn_;
    };
    if (nVertsOut == nPoints)
    {
        type_ = 1;
        V_ = VIn_;
        C_ = CIn_;
    };

    bool isCut((nVertsOut > 0) and (nVertsOut < nPoints));

    if (isCut)
    {
        type_ = 0;

        // Construct all new faces but the purely cutFace
        forAll(inCell_, facei)
        {
            const face& f = mesh_.faces()[inCell_[facei]];

            const List<point>& fPoints(f.points(mesh_.points()));
            label nFPoints(fPoints.size());
            label nVertsOut(0);

            DynamicList<point> fV;

            forAll(fPoints, fpi)
            {
                point sP(fPoints[fpi]);
                point eP(fPoints[(fpi + 1) % nFPoints]);

                scalar sdS((sP - surfPoint_) & surfNorm_);
                scalar sdE((eP - surfPoint_) & surfNorm_);

                if (sign(sdS/mag(sP - surfPoint_)) > 0.0)
                {
                    nVertsOut += 1;
                    fV.append(sP);
                }

                if
                (
                    (
                        sign(sdS/mag(sP - surfPoint_)
                       *sdE/mag(eP - surfPoint_))
                    ) <= 0.0
                )
                {
                    vector eVec((eP - sP));
                    eVec /= mag(eVec);

                    point cP =
                    (
                        sP + ((surfPoint_ - sP) & surfNorm_)
                       /(eVec & surfNorm_)*eVec
                    );

                    // cutCell will have cP instead of sP
                    if (mag(cP - sP) < 2.0*mag(eP - sP))
                    {
                        fV.append(cP);
                    }
                    else
                    {
                        fV.append(sP);
                    }
                }
            }

            if (nVertsOut == 0)
            {
                //~ Info << "fully inner face" << endl;
            }
            else
            {
                v_.append(fV);
                if (nVertsOut == nFPoints)
                {
                    //~ Info << "fully outer face" << endl;
                }
                else
                {
                    nCutFaces_++;
                }
            }
        }

        // Construct the cutFace
        DynamicList<point> fV;
        label cutFaces(0);
        label gFacei(-1);

        List<label> unCheckedFaces(inCell_);
        DynamicList<label> checkedEdges;

        forAll(inCell_, facei)
        {
            if (cutFaces == 0)
            {
                gFacei = inCell_[facei];
            }

            forAll(unCheckedFaces, ufi)
            {
                if (unCheckedFaces[ufi] == gFacei)
                {
                    unCheckedFaces[ufi] = -1;
                    break;
                }
            }

            const labelList& fEdges = mesh_.faceEdges()[gFacei];

            label nCutEdges(0);
            label cutEdge(-1);

            forAll(fEdges, edgei)
            {
                const edge& e = mesh_.edges()[fEdges[edgei]];

                point sP(mesh_.points()[e.start()]);
                point eP(mesh_.points()[e.end()]);

                scalar sdS((sP - surfPoint_) & surfNorm_);
                scalar sdE((eP - surfPoint_) & surfNorm_);

                if (sign(sdS*sdE) < 0.0 or sdS == 0.0)
                {
                    bool toInclude(true);

                    forAll(checkedEdges, cei)
                    {
                        if (checkedEdges[cei] == fEdges[edgei])
                        {
                            toInclude = false;
                            break;
                        }
                    }

                    vector eVec((eP - sP));
                    eVec /= mag(eVec);

                    point cP(vector::zero);
                    if (sdS == 0.0)
                    {
                        cP = sP;
                    }
                    else
                    {
                        cP =
                        (
                            sP + ((surfPoint_ - sP) & surfNorm_)
                           /(eVec & surfNorm_)*eVec
                        );
                    }

                    // cutCell will have cP instead of sP
                    if (toInclude)
                    {
                        cutEdge = fEdges[edgei];
                        // Note (MI): this is important if I first find
                        //            an unchecked cutEdge and afterwards
                        //            the checked one
                        // Note (MI): each cutFace has 2 cutEdges

                        // Append only if the cutPoint is "close" to the
                        // current edge
                        if (mag(cP - sP) < 2.0*mag(eP - sP))
                        {
                            fV.append(cP);
                        }
                        else
                        {
                            fV.append(sP);
                        }
                        //include in the already checked edges
                        checkedEdges.append(cutEdge);
                    }
                    nCutEdges++;
                }

                // Found two cut edges on the current face, finish with the
                // current face
                if (nCutEdges == 2 and cutEdge > 0)
                {
                    // Get the last found cutEdge faces
                    const labelList& edgeFaces = mesh_.edgeFaces()[cutEdge];

                    // identify face neighbor in the current cell
                    forAll(edgeFaces, eFacei)
                    {
                        if (edgeFaces[eFacei] != gFacei)
                        {
                            bool toBreak(false);
                            forAll(unCheckedFaces, cFacei)
                            {
                                if
                                (
                                    edgeFaces[eFacei] == unCheckedFaces[cFacei]
                                )
                                {
                                    gFacei = unCheckedFaces[cFacei];
                                    toBreak = true;
                                    break;
                                }
                            }
                            if (toBreak)
                            {
                                break;
                            }
                        }
                    }

                    cutFaces++;
                    break;
                }

            }

            // I examined all the cutFaces
            if (cutFaces == nCutFaces_)
            {
                break;
            }
        }
        v_.append(fV);
    }

    // ugly, ugly, ugly
    faces_ = v_;
    // Note (MI): in my v_, I have basically a face structure, but
    //            my face structure does not contain labels to individual
    //            vertices. Instead, it contains the complete data

    // Note (LK): do not bother with uncut cells
    if (isCut)
    {
        makeFaceCentresAndAreas();
        makeCellCentreAndVol();
        syncNormals();
    }

    return ((C_ - surfPoint_) & surfNorm_);
}


// ------------------------------------------------------------------------- //

scalar ibCutCell::yOrthoEst()
{
    scalar dotMax(0.0);
    scalar yO(0.0);

    forAll(inCell_, facei)
    {
        const face& f = mesh_.faces()[inCell_[facei]];

        point fC(f.centre(mesh_.points()));
        vector fN(f.normal(mesh_.points()));

        // Flip normals if required
        if ((fN & (fC - CIn_)) < -SMALL)
        {
            fN *= -1.0;
        };

        scalar d = (surfPoint_ - fC) & fN;

        scalar dotC(fN & surfNorm_);
        if (dotC > dotMax)
        {
            dotMax = dotC;
            yO = d;
        }
    }

    // Automatically assumed cut
    type_ = 0;

    // If it fails, use the costly value
    if (yO*(-0.5) < SMALL)
    {
        HFDIBDebugIn(HFDIBDebug::CUTCELL)
            << "Failsafe to yOrtho in cell" << endl;
        yO = yOrtho()*(-2.0);
    };

    return max(yO*(-0.5), SMALL);
}


// ************************************************************************* //

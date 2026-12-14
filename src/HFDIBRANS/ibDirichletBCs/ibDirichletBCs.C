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

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#include "ibDirichletBCs.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void ibDirichletBCs::calcYPlusLam
(
)
{
    yPlusLam_ = 11.0;

    for (int i = 0; i < 10; i++)
    {
        yPlusLam_ = Foam::log(max(E_*yPlusLam_, 1))/kappa_;
    }
}


// ------------------------------------------------------------------------- //

scalar ibDirichletBCs::yPlusTherm
(
    const scalar P,
    const scalar Prat
) const
{
    scalar ypt = 11;
    scalar tolerance = 0.01;
    label maxIters = 10;

    for (int iter = 0; iter < maxIters; ++iter)
    {
        const scalar f = ypt - (Foam::log(E_*ypt)/kappa_ + P)/Prat;
        const scalar df = 1.0 - 1.0/(ypt*kappa_*Prat);
        const scalar yptNew = ypt - f/df;

        if (yptNew < VSMALL)
        {
            return 0;
        }
        else if (mag(yptNew - ypt) < tolerance)
        {
            return yptNew;
        }
        else
        {
            ypt = yptNew;
        }
     }

    return ypt;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

ibDirichletBCs::ibDirichletBCs
(
    const fvMesh& mesh,
    ibMesh& ibMesh,
    const volScalarField& body,
    List<DynamicList<boundaryCell>>& boundaryCells,
    List<DynamicList<surfaceCell>>& surfaceCells,
    labelField& isBoundaryCell
)
:
    mesh_(mesh),
    ibMesh_(ibMesh),
    body_(body),
    boundaryCells_(boundaryCells),
    surfaceCells_(surfaceCells),
    isBoundaryCell_(isBoundaryCell),
    turbulenceProperties_
    (
        IOobject
        (
            "turbulenceProperties",
            "constant",
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    transportProperties_
    (
        IOobject
        (
            "transportProperties",
            "constant",
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    HFDIBDEMDict_
    (
        IOobject
        (
            "HFDIBDEMDict",
            "constant",
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    fvSchemes_
    (
        IOobject
        (
            "fvSchemes",
            "system",
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    yPlusi_
    (
        IOobject
        (
            "yPlusi",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimless, -1.0)
    ),
    uTaui_
    (
        IOobject
        (
            "uTaui",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimless, 0.0)
    ),
    nuti_
    (
        IOobject
        (
            "nuti",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimless, 0.0)
    ),
    kappa_(0.41),
    E_(9.8),
    Prt_(0.85),
    Cmu_(0.09),
    Ceps2_(1.9),
    beta1_(0.075)
{
    // initiate lists
    nutAtIB_.setSize(Pstream::nProcs());
    kAtIB_.setSize(Pstream::nProcs());
    uTauAtIB_.setSize(Pstream::nProcs());

    // read turbulence properties
    turbulenceProperties_.lookup("simulationType") >> simulationType_;

    // read HFDIBDEMDict
    thrSurf_ = readScalar(HFDIBDEMDict_.lookup("surfaceThreshold"));
    useYEff_ = HFDIBDEMDict_.lookupOrDefault<bool>("useEffectiveDist", true);
    uTauType_ =
        HFDIBDEMDict_.lookupOrDefault<word>("uTauType", "freeStreamCell");
    uTauCoeff_ = HFDIBDEMDict_.lookupOrDefault<scalar>("uTauCoeff", 1.0);

    // read boundary conditions
    HFDIBBCsDict_ = HFDIBDEMDict_.subDict("wallFunctions");
    UBC_ = HFDIBBCsDict_.lookupOrDefault<word>("U", "noSlip");
    TBC_ = HFDIBBCsDict_.lookupOrDefault<word>("T", "fixedValue");

    // read simulation type
    if (simulationType_ != "laminar")
    {
        nutWF_ = HFDIBBCsDict_.lookupOrDefault<word>("nut", "undefined");
        alphatWF_ = HFDIBBCsDict_.lookupOrDefault<word>("alphat", "undefined");
        kWF_ = HFDIBBCsDict_.lookupOrDefault<word>("k", "undefined");
        omegaWF_ = HFDIBBCsDict_.lookupOrDefault<word>("omega", "undefined");
        epsilonWF_ =
            HFDIBBCsDict_.lookupOrDefault<word>("epsilon", "undefined");
    }

    // compute turbulence parameters
    Cmu75_ = Foam::pow(Cmu_, 0.75);
    Cmu25_ = pow025(Cmu_);
    Cmu5_ = Foam::sqrt(Cmu_);
    calcYPlusLam();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

ibDirichletBCs::~ibDirichletBCs()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void ibDirichletBCs::setSizeToLists()
{
    // Set size
    scalar bCellSize = boundaryCells_[Pstream::myProcNo()].size();
    nutAtIB_[Pstream::myProcNo()].setSize(bCellSize);
    kAtIB_[Pstream::myProcNo()].setSize(bCellSize);
    uTauAtIB_[Pstream::myProcNo()].setSize(bCellSize);

    // Reset
    nutAtIB_[Pstream::myProcNo()] = 0.0;
    kAtIB_[Pstream::myProcNo()] = 0.0;
    uTauAtIB_[Pstream::myProcNo()] = 0.0;
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::UAtIB
(
    List<vector>& UIB,
    volVectorField& U,
    vector& UIn
)
{
    if (simulationType_ == "laminar" or UBC_ == "noSlip")
    {
        forAll(UIB, uCell)
        {
            // assign zero
            //~ UIB[uCell] = ibZero(UIB[uCell]);
            UIB[uCell] = UIn;
        }
    }

    else if (UBC_ == "partialSlip")
    {
        // read partial clip coefficient
        scalar alpha = HFDIBBCsDict_.lookupOrDefault<scalar>("UCoeff", 0.0);

        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset field
            UIB[bCell] = vector::zero;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get surface normal
            vector normal = boundaryCells_[Pstream::myProcNo()][bCell].sNorm_;

            // calculate value at boundary
            UIB[bCell] += (1 - alpha)*transform(I - sqr(normal), U[cellI]);
        }
    }

    else
    {
        FatalError
            << UBC_ << " condition for U in " << simulationType_
            << " not implemented at the IB" << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::TAtIB
(
    List<scalar>& TIB,
    volScalarField& T,
    scalar& TIn
)
{
    if (TBC_ == "fixedValue")
    {
        forAll(TIB, tCell)
        {
            // assign value
            TIB[tCell] = TIn;
        }
    }

    else if (TBC_ == "zeroGradient")
    {
        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // get cell label
            label inCellI = boundaryCells_[Pstream::myProcNo()][bCell].iCell_;

            // get processor number
            label iProc = boundaryCells_[Pstream::myProcNo()][bCell].iProc_;

            if (iProc == Pstream::myProcNo())
            {
                TIB[bCell] = T[inCellI];
            }

            else
            {
                // get shared face
                label iFace = boundaryCells_[Pstream::myProcNo()][bCell].iFace_;

                // access shared patch
                forAll(mesh_.boundaryMesh(), patchI)
                {
                    if (isA<processorPolyPatch>(mesh_.boundaryMesh()[patchI]))
                    {
                        const processorPolyPatch& procPatch
                            = refCast<const processorPolyPatch>(mesh_.boundaryMesh()[patchI]);

                        // get the neighboring processor id
                        label sProc = (Pstream::myProcNo() == procPatch.myProcNo())
                            ? procPatch.neighbProcNo() : procPatch.myProcNo();

                        if (sProc == iProc)
                        {
                            // access neighbor processor patch
                            const tmp<scalarField> tTN(T.boundaryField()[patchI].patchNeighbourField());
                            const scalarField& TN = tTN();

                            // assign value
                            TIB[bCell] = TN[iFace];
                        }
                    }
                }
            }
        }
    }

    else
    {
        FatalError
            << TBC_ << " condition for T in " << simulationType_
            << " not implemented at the IB" << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::updateUTauAtIB
(
    volScalarField& k
)
{
    // prepare interpolation scheme
    dictionary HFDIBInnerSchemes =
        fvSchemes_.subDict("HFDIBSchemes").subDict("innerSchemes");
    autoPtr<interpolation<scalar>> interpK =
        interpolation<scalar>::New(HFDIBInnerSchemes, k);

    // prepare sync
    List<DynamicList<label>> fCellsToSync(Pstream::nProcs());
    List<DynamicList<point>> fPointsToSync(Pstream::nProcs());
    List<DynamicList<label>> bLabelsToRecv(Pstream::nProcs());

    // if uTau from boundary cell
    if (uTauType_ == "boundaryCell")
    {
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset field
            uTauAtIB_[Pstream::myProcNo()][bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // compute uTau
            uTauAtIB_[Pstream::myProcNo()][bCell] =
                Cmu25_*Foam::sqrt(k[cellI]);
        }
    }

    else if
    (
        uTauType_ == "effectiveDistance"
     or uTauType_ == "cellDistance"
     or uTauType_ == "coeffDistance"
    )
    {
        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset field
            uTauAtIB_[Pstream::myProcNo()][bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;
            label fCell1 = boundaryCells_[Pstream::myProcNo()][bCell].fCell1_;
            label fCell2 = boundaryCells_[Pstream::myProcNo()][bCell].fCell2_;
            label fProc1 = boundaryCells_[Pstream::myProcNo()][bCell].fProc1_;
            label fProc2 = boundaryCells_[Pstream::myProcNo()][bCell].fProc2_;

            // get surface point and normal
            point sPoint = boundaryCells_[Pstream::myProcNo()][bCell].sPoint_;
            vector sNorm = boundaryCells_[Pstream::myProcNo()][bCell].sNorm_;

            // get distance
            scalar dist(0.0);
            if (uTauType_ == "effectiveDistance")
            {
                dist = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else if (uTauType_ == "cellDistance")
            {
                dist = ibMesh_.getCellSize(cellI, sNorm);
            }
            else if (uTauType_ == "coeffDistance")
            {
                dist = 1.0; // Note (LK): value set by uTauCoeff
            }

            // fictional point in effective distance
            point distPoint = sPoint + uTauCoeff_*dist*sNorm;

            // check in which cell the point is
            label kCell;
            label kProc;
            if (ibMesh_.pointInCell(distPoint, cellI))
            {
                kCell = cellI;
                kProc = Pstream::myProcNo();
            }
            // Note (LK): the distPoint should not be farther than one
            // cell away
            else //~ if (ibMesh_.pointInCell(yEffPoint, fCell1))
            {
                kCell = fCell1;
                kProc = fProc1;
            }
            //~ else
            //~ {
                //~ kCell = fCell2;
                //~ kProc = fProc2;
            //~ }

            if (kProc == Pstream::myProcNo())
            {
                // interpolate k
                scalar kPoint = interpK->interpolate(distPoint, kCell);

                // compute friction velocity
                uTauAtIB_[Pstream::myProcNo()][bCell] =
                    Cmu25_*Foam::sqrt(kPoint);
            }

            else
            {
                fCellsToSync[kProc].append(kCell);
                fPointsToSync[kProc].append(distPoint);
                bLabelsToRecv[kProc].append(bCell);
            }
        }
    }

    else if (uTauType_ == "freeStreamCell" or uTauType_ == "interpPoint")
    {
        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset field
            uTauAtIB_[Pstream::myProcNo()][bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // prepare
            label fCell(0);
            label fProc(-1);
            point fPoint(vector::zero);

            // use the first interpolation point
            fCell = boundaryCells_[Pstream::myProcNo()][bCell].fCell1_;
            fProc = boundaryCells_[Pstream::myProcNo()][bCell].fProc1_;
            fPoint = boundaryCells_[Pstream::myProcNo()][bCell].fPoint1_;

            // check body -- Note (LK): not really working for pipe or
            // anything, but idea to smooth out
            //~ if (body_[cellI] < thrSurf_)
            //~ {
                //~ fCell = boundaryCells_[Pstream::myProcNo()][bCell].fCell1_;
                //~ fProc = boundaryCells_[Pstream::myProcNo()][bCell].fProc1_;
                //~ fPoint =
            //~         boundaryCells_[Pstream::myProcNo()][bCell].fPoint1_;
            //~ }
            //~ else
            //~ {
                //~ fCell = boundaryCells_[Pstream::myProcNo()][bCell].fCell2_;
                //~ fProc = boundaryCells_[Pstream::myProcNo()][bCell].fProc2_;
                //~ fPoint =
            //          boundaryCells_[Pstream::myProcNo()][bCell].fPoint2_;
            //~ }

            // compute uTau based on values from the free stream
            if (Pstream::myProcNo() == fProc)
            {
                if (uTauType_ == "interpPoint")
                {
                    // interpolate k
                    scalar kPoint = interpK->interpolate(fPoint, fCell);

                    // compute friction velocity
                    uTauAtIB_[Pstream::myProcNo()][bCell] =
                        Cmu25_*Foam::sqrt(kPoint);
                }

                else
                {
                    // compute friction velocity
                    uTauAtIB_[Pstream::myProcNo()][bCell] =
                        Cmu25_*Foam::sqrt(k[fCell]);
                }
            }

            else if (fProc == -1)
            {
                // get uTau from the boundary cell itself
                uTauAtIB_[Pstream::myProcNo()][bCell] =
                    Cmu25_*Foam::sqrt(k[cellI]);
            }

            else
            {
                fCellsToSync[fProc].append(fCell);
                fPointsToSync[fProc].append(fPoint);
                bLabelsToRecv[fProc].append(bCell);
            }
        }
    }

    else
    {
        FatalError
            << "uTau calculation type " << uTauType_
            << " not implemented" << exit(FatalError);
    }

    // sync with other processors
    PstreamBuffers pBufsFCells(Pstream::commsTypes::nonBlocking);
    PstreamBuffers pBufsFPoints(Pstream::commsTypes::nonBlocking);
    for (label proci = 0; proci < Pstream::nProcs(); proci++)
    {
        if (proci != Pstream::myProcNo())
        {
            UOPstream sendFCells(proci, pBufsFCells);
            UOPstream sendFPoints(proci, pBufsFPoints);
            sendFCells << fCellsToSync[proci];
            sendFPoints << fPointsToSync[proci];
        }
    }

    pBufsFCells.finishedSends();
    pBufsFPoints.finishedSends();

    // recieve
    List<DynamicList<scalar>> uTausToRetr(Pstream::nProcs());
    for (label proci = 0; proci < Pstream::nProcs(); proci++)
    {
        if (proci != Pstream::myProcNo())
        {
            UIPstream recvFCells(proci, pBufsFCells);
            UIPstream recvFPoints(proci, pBufsFPoints);
            DynamicList<label> recFCells (recvFCells);
            DynamicList<point> recFPoints (recvFPoints);

            forAll(recFCells, rCell)
            {
                // get the cell label
                label recCell = recFCells[rCell];
                point recPoint = recFPoints[rCell];

                scalar uTau;
                if
                (
                    uTauType_ == "interpPoint"
                 or uTauType_ == "effectiveDistance"
                )
                {
                    // interpolate k
                    scalar kPoint = interpK->interpolate(recPoint, recCell);

                    // compute friction velocity
                    uTau = Cmu25_*Foam::sqrt(kPoint);
                }

                else
                {
                    // compute friction velocity
                    uTau = Cmu25_*Foam::sqrt(k[recCell]);
                }

                uTausToRetr[proci].append(uTau);
            }
        }
    }

    // return
    for (label proci = 0; proci < Pstream::nProcs(); proci++)
    {
        if (proci != Pstream::myProcNo())
        {
            UOPstream sendUTaus(proci, pBufsFCells);
            sendUTaus << uTausToRetr[proci];
        }
    }

    pBufsFCells.finishedSends();

    List<DynamicList<scalar>> uTausCmpl(Pstream::nProcs());
    for (label proci = 0; proci < Pstream::nProcs(); proci++)
    {
        if (proci != Pstream::myProcNo())
        {
            UIPstream recvUTaus(proci, pBufsFCells);
            DynamicList<scalar> recUTaus (recvUTaus);
            uTausCmpl[proci] = recUTaus;
        }
    }

    pBufsFCells.clear();

    // complete uTau
    for (label proci = 0; proci < Pstream::nProcs(); proci++)
    {
        if (proci != Pstream::myProcNo())
        {
            forAll(uTausCmpl[proci], rCell)
            {
                scalar uTau = uTausCmpl[proci][rCell];
                label bLabel = bLabelsToRecv[proci][rCell];

                uTauAtIB_[Pstream::myProcNo()][bLabel] = uTau;
            }
        }
    }

    // save
    saveUTau();
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::nutAtIB
(
    volScalarField& k,
    volScalarField& nu
)
{
    if (simulationType_ == "laminar")
    {
        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            nutAtIB_[Pstream::myProcNo()][bCell] = 0.0;
        }
    }

    else if (nutWF_ == "nutkWallFunction")
    {
        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset field
            nutAtIB_[Pstream::myProcNo()][bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get distance to the surface
            scalar yOrtho;
            if (useYEff_)
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
            }

            // get the friction velocity
            scalar uTau = uTauAtIB_[Pstream::myProcNo()][bCell];

            // compute yPlus
            scalar yPlus = uTau*yOrtho/nu[cellI];

            // saves for later interpolation
            yPlusi_[cellI] = yPlus;

            // compute the values at the surface
            if (yPlus > yPlusLam_)
            {
                nutAtIB_[Pstream::myProcNo()][bCell] =
                    nu[cellI]*(yPlus*kappa_/Foam::log(E_*yPlus) - 1.0);
            }

            // save
            nuti_[cellI] = nutAtIB_[Pstream::myProcNo()][bCell];
        }
    }

    else
    {
        FatalError
            << nutWF_ << " condition for nut not implemented at the IB"
            << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::correctAlphatAtIB
(
    List<scalar>& alphatIB,
    const volScalarField& nu
)
{
    if (alphatWF_ == "alphatJayatillekeWallFunction")
    {
        // Molecular Prandtl number
        const scalar Pr
        (
            dimensionedScalar("Pr", dimless, transportProperties_).value()
        );

        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get distance to the surface
            scalar yOrtho;
            if (useYEff_)
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
            }

            // get the friction velocity
            scalar uTau = uTauAtIB_[Pstream::myProcNo()][bCell];

            // compute yPlus
            scalar yPlus = uTau*yOrtho/nu[cellI];

            // saves for later interpolation
            yPlusi_[cellI] = yPlus;

            // Molecular-to-turbulent Prandtl number ratio
            const scalar Prat = Pr/Prt_;

            // Thermal sublayer thickness
            // Psmooth function in source
            const scalar P =
            (
                9.24
               *(Foam::pow(Prat, 0.75) - 1.0)
               *(1.0 + 0.28*Foam::exp(-0.007*Prat))
            );
            const scalar yPlusTherm = this->yPlusTherm(P, Prat);

            // Update turbulent thermal conductivity
            if (yPlus > yPlusTherm)
            {
                const scalar kt =
                (
                    nu[cellI]
                   *(yPlus/(Prt_*(Foam::log(E_*yPlus)/kappa_ + P)) - 1.0/Pr)
                );
                alphatIB[bCell] = max(scalar(0), kt);
            }
            else
            {
                alphatIB[bCell] = 0.0;
            }
        }
    }

    else if (simulationType_ == "laminar")
    {
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            alphatIB[bCell] = 0.0;
        }
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::kAtIB
(
    List<scalar>& kIB,
    volScalarField& k,
    volScalarField& nu
)
{
    if (kWF_ == "kLowReWallFunction")
    {
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get distance to the surface
            scalar yOrtho;
            if (useYEff_)
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
            }

            // get the friction velocity
            scalar uTau = uTauAtIB_[Pstream::myProcNo()][bCell];

            // compute yPlus
            scalar yPlus = uTau*yOrtho/nu[cellI];

            // saves for later interpolation
            yPlusi_[cellI] = yPlus;

            // compute the values at the surface
            if (yPlus > yPlusLam_)
            {
                scalar Ck = -0.416;
                scalar Bk = 8.366;
                kIB[bCell] = (Ck/kappa_*Foam::log(yPlus) + Bk)*sqr(uTau);
            }

            else
            {
                scalar C = 11.0;
                scalar Cf =
                    (1.0/sqr(yPlus + C) + 2.0*yPlus/pow3(C) - 1.0/sqr(C));
                kIB[bCell] = (2400.0/sqr(Ceps2_)*Cf)*sqr(uTau);
            }
        }

        // ensure stability of computations
        forAll(kIB, bCell)
        {
            kIB[bCell] = max(kIB[bCell], SMALL);
        }

        // save
        forAll(kIB, bCell)
        {
            kAtIB_[Pstream::myProcNo()][bCell] = kIB[bCell];
        }
    }

    else
    {
        FatalError
            << kWF_ << " condition for k not implemented at the IB"
            << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::omegaGAtIB
(
    List<scalar>& omegaIB,
    List<scalar>& GIB,
    volScalarField::Internal& G,
    const volVectorField& U,
    volScalarField& k,
    volScalarField& nu
)
{
    if (omegaWF_ == "omegaWallFunction")
    {
        // blending switch
        bool blended(false); // should be an option

        // load near wall dist
        //~ nearWallDist yWall(mesh_); // not used now

        // get surface normal gradient
        List<DynamicList<vector>> snGradU;
        snGradU.setSize(Pstream::nProcs());
        snGradUAtIB(U, snGradU);

        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset fields
            omegaIB[bCell] = 0.0;
            GIB[bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get distance to the surface
            scalar yOrtho;
            if (useYEff_)
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
            }

            // compute magnitude of snGrad of U at the surface
            scalar magGradUWall = mag(snGradU[Pstream::myProcNo()][bCell]);

            // get the friction velocity
            scalar uTau = uTauAtIB_[Pstream::myProcNo()][bCell];

            // compute local Reynolds number
            scalar Rey = yOrtho*uTau/nu[cellI];
            Rey /= Cmu25_;

            // compute normalized variables
            const scalar yPlus = Cmu25_*Rey;
            const scalar uPlus = (1/kappa_)*Foam::log(E_*yPlus);

            // saves for later interpolation
            yPlusi_[cellI] = yPlus;

            // compute the values at the surface
            if (blended)
            {
                const scalar lamFrac = Foam::exp(-Rey/11);
                const scalar turbFrac = 1 - lamFrac;

                const scalar uStar = Foam::sqrt
                (
                    lamFrac*nu[cellI]*magGradUWall + turbFrac*sqr(uTau)
                );

                const scalar omegaVis = 6*nu[cellI]/(beta1_*Foam::sqr(yOrtho));
                const scalar omegaLog = uStar/(Cmu5_*kappa_*yOrtho);

                omegaIB[bCell] = lamFrac*omegaVis + turbFrac*omegaLog;
                GIB[bCell] =
                (
                    lamFrac*G[cellI] + turbFrac
                   *sqr(uStar*magGradUWall*yOrtho/uPlus)
                   /(nu[cellI]*kappa_*yPlus)
                );
            }

            else
            {
                if (yPlus < yPlusLam_)
                {
                    omegaIB[bCell] = 6*nu[cellI]/(beta1_*Foam::sqr(yOrtho));
                    GIB[bCell] = G[cellI];
                }

                else
                {
                    const scalar uStar = uTau;

                    omegaIB[bCell] = uStar/(Cmu5_*kappa_*yOrtho);
                    GIB[bCell] =
                    (
                        sqr(uStar*magGradUWall*yOrtho/uPlus)
                       /(nu[cellI]*kappa_*yPlus)
                    );
                }
            }
        }
    }

    else
    {
        FatalError
            << omegaWF_
            << " condition for omega and G not implemented at the IB"
            << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::epsilonGAtIB
(
    List<scalar>& epsilonIB,
    List<scalar>& GIB,
    volScalarField::Internal& G,
    const volVectorField& U,
    volScalarField& k,
    volScalarField& nu
)
{
    if (epsilonWF_ == "epsilonWallFunction")
    {
        // load near wall dist
        //~ nearWallDist yWall(mesh_); // not used now

        // get surface normal gradient
        List<DynamicList<vector>> snGradU;
        snGradU.setSize(Pstream::nProcs());
        snGradUAtIB(U, snGradU);

        // loop over boundary cells
        forAll(boundaryCells_[Pstream::myProcNo()], bCell)
        {
            // reset fields
            epsilonIB[bCell] = 0.0;
            GIB[bCell] = 0.0;

            // get cell label
            label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

            // get distance to the surface
            scalar yOrtho;
            if (useYEff_)
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
            }
            else
            {
                yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
            }

            // compute magnitude of snGrad of U at the surface
            scalar magGradUWall = mag(snGradU[Pstream::myProcNo()][bCell]);

            // get the friction velocity
            scalar uTau = uTauAtIB_[Pstream::myProcNo()][bCell];

            // compute local Reynolds number
            scalar Rey = yOrtho*uTau/nu[cellI];
            Rey /= Cmu25_;

            // compute normalized variables
            const scalar yPlus = Cmu25_*Rey;

            // saves for later interpolation
            yPlusi_[cellI] = yPlus;

            if (yPlus > yPlusLam_)
            {
                epsilonIB[bCell] = pow3(uTau)/(kappa_*yOrtho);
                GIB[bCell] =
                (
                    (nutAtIB_[Pstream::myProcNo()][bCell] + nu[cellI])
                   *magGradUWall*uTau/(kappa_*yOrtho)
                );
            }

            else
            {
                epsilonIB[bCell] = 2.0*k[cellI]*nu[cellI]/sqr(yOrtho);
                GIB[bCell] = G[cellI];
            }
        }
    }

    else
    {
        FatalError
            << epsilonWF_
            << " condition for epsilon and G not implemented at the IB"
            << exit(FatalError);
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::calculateWallShearStress
(
    volVectorField& tauw,
    const volVectorField& U,
    const volScalarField& nu
)
{
    // reset
    tauw *= 0.0;

    // prepare list
    List<vector> tauwIB;
    tauwIB.setSize(boundaryCells_[Pstream::myProcNo()].size());

    // prepare grad fields
    volTensorField gradU = fvc::grad(U);
    List<DynamicList<vector>> snGradU;
    snGradU.setSize(Pstream::nProcs());
    snGradUAtIB(U, snGradU);

    // loop over boundar cells
    forAll(boundaryCells_[Pstream::myProcNo()], bCell)
    {
        // get cell label
        label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

        // calculate effective nu
        scalar nuEff = nu[cellI] + nutAtIB_[Pstream::myProcNo()][bCell];

        // correct gradient
        vector normal = boundaryCells_[Pstream::myProcNo()][bCell].sNorm_;
        tensor correction =
        (
            normal
           *(snGradU[Pstream::myProcNo()][bCell] - (normal & gradU[cellI]))
        );

        // calculate dev tau
        symmTensor devTau = -nuEff*dev(twoSymm(gradU[cellI] + correction));

        // calculate wall shear stress
        tauwIB[bCell] = -normal & devTau;

        // save
        tauw[cellI] = tauwIB[bCell];
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::calculateForces
(
    volVectorField& fN,
    volVectorField& fT,
    volVectorField& tauw,
    const volScalarField& p,
    dictionary forceDict
)
{
    // reset fields
    fN *= 0.0;
    fT *= 0.0;

    // save for check
    volScalarField surfAdded
    (
        IOobject
        (
            "surfAdded",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimless, 0.0)
    );

    volVectorField surfPoints
    (
        IOobject
        (
            "surfPoints",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedVector("zero", dimless, vector::zero)
    );

    volVectorField tauws
    (
        IOobject
        (
            "tauws",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedVector("zero", dimless, vector::zero)
    );

    // read dict
    scalar rhoInf = forceDict.lookupOrDefault<scalar>("rhoInf", 1000.0);
    scalar pRef = forceDict.lookupOrDefault<scalar>("pRef", 0.0);

    // go through boundary cells
    forAll(boundaryCells_[Pstream::myProcNo()], bCell)
    {
        // get cell label
        label outCellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;
        label inCellI = boundaryCells_[Pstream::myProcNo()][bCell].iCell_;

        // save to added
        // Note (LK): type 0
        if (body_[outCellI] < 0.5 && body_[outCellI] >= thrSurf_)
        {
            surfAdded[outCellI] += 1.0;
        }
        // Note (LK): type 1
        else if (body_[outCellI] < thrSurf_ && body_[inCellI] < 1.0 - thrSurf_)
        {
            surfAdded[inCellI] += 1.0;
        }
         // Note (LK): type 2
        else
        {
            surfAdded[outCellI] += 1.0;
        }
    }

    // go through boundary cells
    forAll(boundaryCells_[Pstream::myProcNo()], bCell)
    {
        // get cell label
        label outCellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;
        label inCellI = boundaryCells_[Pstream::myProcNo()][bCell].iCell_;

        // decide where to put
        label whereI(outCellI);

        if (body_[outCellI] < thrSurf_ && body_[inCellI] < 1.0 - thrSurf_)
        {
            whereI = inCellI;
        }

        else
        {
            whereI = outCellI;
        }

        // get and save surf point
        surfPoints[whereI] =
            boundaryCells_[Pstream::myProcNo()][bCell].sPoint_;

        // add wall shear stress
        tauws[whereI] += tauw[outCellI]/surfAdded[whereI];

        // get surface normal
        vector normal = -1*boundaryCells_[Pstream::myProcNo()][bCell].sNorm_;

        // get surface area
        scalar sA = boundaryCells_[Pstream::myProcNo()][bCell].sArea_;

        // calculate normal force
        // Note (LK): zero gradient considered
        fN[whereI] +=
            rhoInf*normal*sA*(p[outCellI] - pRef/rhoInf)/surfAdded[whereI];

        // calculate tangential force
        // Note (LK): minus in calculation of tauw
        fT[whereI] += -1*sA*rhoInf*tauw[outCellI]/surfAdded[whereI];
    }

    // check if some surface cells were skipped
    forAll(surfaceCells_[Pstream::myProcNo()], sCell)
    {
        // get cell label
        label cellI = surfaceCells_[Pstream::myProcNo()][sCell].sCell_;

        // cell already added
        if (surfAdded[cellI] > 0.1)
        {
            continue;
        }

        // prepare surf point and normal
        vector normal = -1*surfaceCells_[Pstream::myProcNo()][sCell].sNorm_;
        point surfPoint = surfaceCells_[Pstream::myProcNo()][sCell].sPoint_;

        // get surface area
        scalar sA = surfaceCells_[Pstream::myProcNo()][sCell].sArea_;

        // prepare total weight and value
        scalar totWeight(0.0);
        vector totTauws(vector::zero);

        // get values from neighbors
        forAll(mesh_.cells()[cellI], fI)
        {
            // get face label
            label faceI = mesh_.cells()[cellI][fI];

            // skip boundary faces
            if (!mesh_.isInternalFace(faceI))
            {
                continue;
            }

            // get owner and neighbor
            label owner(mesh_.owner()[faceI]);
            label neighbor(mesh_.neighbour()[faceI]);

            // get cell neighbor
            label nI(neighbor);
            if (neighbor == cellI)
            {
                nI = owner;
            }

            // check if added from boundary cells
            if (surfAdded[nI] > 0.1)
            {
                point nSurfPoint = surfPoints[nI];
                scalar dist = mag(nSurfPoint - surfPoint);
                scalar weight = 1.0/dist;

                // add
                totWeight += weight;
                totTauws += weight*tauws[nI];
            }
        }

        // divide by total weight
        totTauws /= totWeight;

        // calculate forces
        fN[cellI] += rhoInf*normal*sA*(p[cellI] - pRef/rhoInf);
        fT[cellI] += -1*sA*rhoInf*totTauws;

        // check as added
        surfAdded[cellI] += 1.0;
    }

    // Note (LK): check what was added
    surfAdded.write();
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::calculateForceCoeffs
(
    scalar& Cl,
    scalar& Cd,
    volVectorField& fN,
    volVectorField& fT,
    dictionary forceDict
)
{
    // read dict
    scalar rhoInf = forceDict.lookupOrDefault<scalar>("rhoInf", 1000.0);
    scalar magUInf = forceDict.lookupOrDefault<scalar>("magUInf", 1.0);
    scalar ARef = forceDict.lookupOrDefault<scalar>("ARef", 1.0);
    vector liftDir =
        forceDict.lookupOrDefault<vector>("liftDir", vector(0,1,0));
    vector dragDir =
        forceDict.lookupOrDefault<vector>("dragDir", vector(1,0,0));

    // calculate dynamic pressure
    scalar pDyn = 0.5*rhoInf*magUInf*magUInf;

    // calculate total force
    Field<vector> totForce = fN + fT;

    // calculate coeffs fields
    Field<scalar> fieldCl = (totForce & liftDir)/(ARef*pDyn);
    Field<scalar> fieldCd = (totForce & dragDir)/(ARef*pDyn);

    // calculate coefficients
    Cl = sum(fieldCl);
    Cd = sum(fieldCd);
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::saveUTau
(
)
{
    // reset saved data
    uTaui_ *= 0.0;

    // loop over boundary cells
    forAll(boundaryCells_[Pstream::myProcNo()], bCell)
    {
        // get cell label
        label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

        // save
        uTaui_[cellI] = uTauAtIB_[Pstream::myProcNo()][bCell];
    }
}


// ------------------------------------------------------------------------- //

void ibDirichletBCs::snGradUAtIB
(
    const volVectorField& U,
    List<DynamicList<vector>>& snGradU
)
{
    // Note (LK): possibility to add new sn grad schemes here

    // loop over boundary cells
    forAll(boundaryCells_[Pstream::myProcNo()], bCell)
    {
        // get the cell label
        label cellI = boundaryCells_[Pstream::myProcNo()][bCell].bCell_;

        // get distance to the surface
        scalar yOrtho;
        if (useYEff_)
        {
            yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yEff_;
        }
        else
        {
            yOrtho = boundaryCells_[Pstream::myProcNo()][bCell].yOrtho_;
        }

        // calculate surface normal gradient
        // Note (LK): not moving solid considered, should be changed
        vector snGrad = (vector::zero - U[cellI])/yOrtho;

        // assign
        snGradU[Pstream::myProcNo()].append(snGrad);
    }
}


// ************************************************************************* //

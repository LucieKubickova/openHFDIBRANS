/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    scalarTransportFoam

Description
    Solves the steady or transient transport equation for a passive scalar.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"

#include "openHFDIBRANS.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    simpleControl simple(mesh);

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nCalculating scalar transport\n" << endl;

    #include "CourantNo.H"

    // read simple dict
    dictionary HFDIBSIMPLEDict = simple.dict().subDict("HFDIB").subDict("T");
    word surfaceType;
    HFDIBSIMPLEDict.lookup("surfaceType") >> surfaceType;
    scalar boundaryVal = readScalar(HFDIBSIMPLEDict.lookup("boundaryValue"));
    scalar tolEqn = readScalar(HFDIBSIMPLEDict.lookup("tolEqn"));
    scalar maxEqnIters = readScalar(HFDIBSIMPLEDict.lookup("maxEqnIters"));
    scalar TIn = readScalar(HFDIBSIMPLEDict.lookup("valInside"));
    bool solveTInSolid = HFDIBSIMPLEDict.lookupOrDefault<bool>("solveTInSolid", false);

    // prepare HFDIBRANS
    openHFDIBRANS HFDIBRANS(mesh, lambda);
    HFDIBRANS.createBaseSurface(surface, surfaceType, boundaryVal);

    // correct DT in solid
    scalar DTIn = readScalar(HFDIBSIMPLEDict.lookup("diffusivityInSolid"));
    HFDIBRANS.setScalarInSolid(DTEff, DTIn);

    // prepare T field
    Ti *= 0.0;
    Ti.correctBoundaryConditions();

    while (simple.loop(runTime))
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        // HFDIBRANS -- NOTE: this before or inside non-orthogonal loop?
        HFDIBRANS.computeTi(T, Ti, surfaceType, TIn, boundaryVal);
        HFDIBRANS.updateSurface(surface, surfaceType, boundaryVal);

        while (simple.correctNonOrthogonal())
        {
            fvScalarMatrix TEqn
            (
                fvm::ddt(T)
              //~ + (1 - lambda)*fvm::div(phi, T)
              + fvm::div(phi, T)
              - fvm::laplacian(DTEff, T)
             ==
                fvOptions(T)
            );

            TEqn.relax();
            fvOptions.constrain(TEqn);

            for (label nCorr = 0; nCorr < maxEqnIters; nCorr++)
            {
                // HFDIBRANS: update source
                if (!solveTInSolid)
                {
                    Tq = surface*(TEqn.A()*Ti - TEqn.H());
                }

                // HFDIBRANS: add to T equation
                TEqn -= Tq;
                            
                solve(TEqn);

                Info<< "HFDIB: Max error in T -> Ti is "
                    << (max(mag(surface*(Ti - T))).value()) << endl;

                if (max(surface*(Ti - T)).value() < tolEqn)
                {
                    Info<< "HFDIB: T converged to Ti within max tolerance "
                        << tolEqn << endl;
                    break;
                }

                // apply correction
                T += 1.0*surface*(Ti - T);
            }

            fvOptions.correct(T);
        }

        runTime.write();
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //

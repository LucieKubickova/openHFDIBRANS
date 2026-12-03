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

Application
    createLambdaBoundary

Description
    TODO: a description

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fvcSmooth.H"
#include "wallPolyPatch.H"
#include "faceSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // load HFDIBDEM dictionary
    IOdictionary HFDIBDEMDict
    (
        IOobject
        (
            "HFDIBDEMDict",
            "constant",
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    // set parameters
    scalar thrSurf(readScalar(HFDIBDEMDict.lookup("surfaceThreshold")));

    // create lambda field
    volScalarField lambda
    (
        IOobject
        (
            "lambda",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    // correct boundary of the lambda field
    forAll(mesh.boundaryMesh(), patchID)
    {
        forAll(mesh.boundary()[patchID].Cf(), faceID)
        {
            label owner =
                mesh.faceOwner()[mesh.boundary()[patchID].start() + faceID];
            // boundaryField() is read-only
            lambda.boundaryFieldRef()[patchID][faceID] = lambda[owner];
        }
    }

    // create a face set consisting boundary faces the adjacent
    // cells of which have lambda > 0.5
    DynamicList<label> bFacesInsideLambda;

    forAll(mesh.boundaryMesh(), patchID)
    {
        if (isA<wallPolyPatch>(mesh.boundaryMesh()[patchID]))
        {
            forAll(mesh.boundary()[patchID].Cf(), faceID)
            {
                label owner =
                    mesh.faceOwner()[mesh.boundary()[patchID].start() + faceID];

                if (lambda[owner] > thrSurf)
                {
                    bFacesInsideLambda.append
                    (
                        mesh.boundary()[patchID].start() + faceID
                    );
                }
            }
        }
    }

    // write the face set
    faceSet inFacesSet
    (
        IOobject
        (
            "bFacesInsideLambda",
            polyMesh::meshSubDir/"sets",
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        )
    );

    word outDir("./constant/polyMesh/sets");
    if (!isDir(outDir))
    {
        mkDir(outDir);
    }

    OFstream outFile(outDir + "/bFacesInsideLambda");
    inFacesSet.writeHeader(outFile);
    outFile
        << bFacesInsideLambda << endl;
    outFile
        << "// ***********************************************************"
        <<"************** //";

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //

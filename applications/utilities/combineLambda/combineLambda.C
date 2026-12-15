/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2015 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

int main(int argc, char *argv[])
{
    // prepare argument list
    argList::noParallel();

	// add options for stl name and lambda name
    argList::addOption
    (
        "lambdaKeyOne",
        "word",
        "key to name of first lambda field"
    );

    argList::addOption
    (
        "lambdaKeyTwo",
        "word",
        "key to name of second lambda field"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

	// read options
	word lambdaKeyOne = "lambdaNameOne";
    if (args.found("lambdaKeyOne"))
    {
        args.readIfPresent("lambdaKeyOne", lambdaKeyOne);
    }

	word lambdaKeyTwo = "lambdaNameTwo";
    if (args.found("lambdaKeyTwo"))
    {
        args.readIfPresent("lambdaKeyTwo", lambdaKeyTwo);
    }

	// Load dictionary
	Info<< "Reading HFDIBDEMDict\n" << endl;
	IOdictionary HFDIBDEMDict
	(
		IOobject
		(
			"HFDIBDEMDict",
			runTime.constant(),
			mesh,
			IOobject::MUST_READ,
			IOobject::NO_WRITE
		)
	);

	// read dictionary
	word lambdaNameOne = 
		HFDIBDEMDict.lookupOrDefault<word>(lambdaKeyOne, "lambdaOne");
	word lambdaNameTwo = 
		HFDIBDEMDict.lookupOrDefault<word>(lambdaKeyTwo, "lambdaTwo");

	// read lambda field
	volScalarField lambdaOne
	(
		IOobject
		(
			lambdaNameOne,
			runTime.timeName(),
			mesh,
			IOobject::MUST_READ,
			IOobject::NO_WRITE
		),
		mesh
	);

	volScalarField lambdaTwo
	(
		IOobject
		(
			lambdaNameTwo,
			runTime.timeName(),
			mesh,
			IOobject::MUST_READ,
			IOobject::NO_WRITE
		),
		mesh
	);

	// read blank lambda field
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

	forAll(lambda, cellI)
	{
		lambda[cellI] = max(lambdaOne[cellI], lambdaTwo[cellI]);
		lambda[cellI] = min(max(0.0, lambda[cellI]), 1.0);
	}

	lambda.write();

	Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

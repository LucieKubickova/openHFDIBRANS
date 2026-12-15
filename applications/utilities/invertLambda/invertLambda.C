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
    argList::noParallel();

	// add option for lambda name
    argList::addOption
    (
        "lambdaKey",
        "word",
        "key to name of lambda field to generate"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

	// read options
	word lambdaKey = "lambdaName";
    if (args.found("lambdaKey"))
    {
        args.readIfPresent("lambdaKey", lambdaKey);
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
	word lambdaName = 
		HFDIBDEMDict.lookupOrDefault<word>(lambdaKey, "lambda");

	// read lambda field
	volScalarField lambda
	(
		IOobject
		(
			lambdaName,
			runTime.timeName(),
			mesh,
			IOobject::MUST_READ,
			IOobject::NO_WRITE
		),
		mesh
	);

	forAll(lambda, cellI)
	{
		lambda[cellI] = 1 - lambda[cellI];
		lambda[cellI] = min(max(0.0, lambda[cellI]), 1.0);
	}

	lambda.write();

	Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

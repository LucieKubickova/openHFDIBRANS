/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2016-2020 OpenFOAM Foundation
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

//~ #include "HFDIBLaminarModel.H"
#include "HFDIBStokes.H"

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

template<class BasicHFDIBMomentumTransportModel>
void Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::printCoeffs
(
    const word& type
)
{
    if (printCoeffs_)
    {
        Info<< coeffDict_.dictName() << coeffDict_ << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicHFDIBMomentumTransportModel>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::HFDIBLaminarModel
(
    const word& type,
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport
)
:
    BasicHFDIBMomentumTransportModel
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport
    ),

    // Note: do not change to HFDIBLaminar
    HFDIBLaminarDict_(this->subOrEmptyDict("laminar")),
    printCoeffs_
    (
        HFDIBLaminarDict_.lookupOrDefault<Switch>
        (
            "printCoeffs",
            false
        )
    ),
    coeffDict_(HFDIBLaminarDict_.optionalSubDict(type + "Coeffs"))
{
    // Force the construction of the mesh deltaCoeffs which may be needed
    // for the construction of the derived models and BCs
    this->mesh_.deltaCoeffs();
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

template<class BasicHFDIBMomentumTransportModel>
Foam::autoPtr<Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::New
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport
)
{
    const IOdictionary modelDict
    (
        HFDIBmomentumTransportModel::readModelDict
        (
            U.db(),
            alphaRhoPhi.group()
        )
    );

    if (modelDict.found("laminar")) // Note: do not change to HFDIBLaminar
    {
        const word modelType
        (
            // Note: do not change to HFDIBLaminar
            modelDict.subDict("laminar").found("model")
          ? modelDict.subDict("laminar").lookup("model")
          : modelDict.subDict("laminar").lookup("laminarModel")
        );

        Info<< "Selecting HFDIBLaminar stress model " << modelType << endl;

        typename dictionaryConstructorTable::iterator cstrIter =
            dictionaryConstructorTablePtr_->find(modelType);

        if (cstrIter == dictionaryConstructorTablePtr_->end())
        {
            FatalErrorInFunction
                << "Unknown HFDIBLaminarModel type "
                << modelType << nl << nl
                << "Valid HFDIBLaminarModel types:" << endl
                << dictionaryConstructorTablePtr_->sortedToc()
                << exit(FatalError);
        }

        return autoPtr<HFDIBLaminarModel>
        (
            cstrIter()
            (
                alpha,
                rho,
                U,
                alphaRhoPhi,
                phi,
                transport
            )
        );
    }
    else
    {
        Info<< "Selecting HFDIBLaminar stress model "
            << HFDIBLaminarModels::
               HFDIBStokes<BasicHFDIBMomentumTransportModel>::typeName
            << endl;

        return autoPtr<HFDIBLaminarModel>
        (
            new HFDIBLaminarModels::
            HFDIBStokes<BasicHFDIBMomentumTransportModel>
            (
                alpha,
                rho,
                U,
                alphaRhoPhi,
                phi,
                transport
            )
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicHFDIBMomentumTransportModel>
bool Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::read()
{
    if (BasicHFDIBMomentumTransportModel::read())
    {
        // Note: do not change to HFDIBLaminar
        HFDIBLaminarDict_ <<= this->subDict("laminar");

        coeffDict_ <<= HFDIBLaminarDict_.optionalSubDict(type() + "Coeffs");

        return true;
    }
    else
    {
        return false;
    }
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::volScalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::nut() const
{
    return volScalarField::New
    (
        IOobject::groupName("nut", this->alphaRhoPhi_.group()),
        this->mesh_,
        dimensionedScalar(dimViscosity, 0)
    );
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::scalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::nut
(
    const label patchi
) const
{
    return tmp<scalarField>
    (
        new scalarField(this->mesh_.boundary()[patchi].size(), 0.0)
    );
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::volScalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::nuEff() const
{
    return volScalarField::New
    (
        IOobject::groupName("nuEff", this->alphaRhoPhi_.group()),
        this->nu()
    );
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::scalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::nuEff
(
    const label patchi
) const
{
    return this->nu(patchi);
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::volScalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::k() const
{
    return volScalarField::New
    (
        IOobject::groupName("k", this->alphaRhoPhi_.group()),
        this->mesh_,
        dimensionedScalar(sqr(this->U_.dimensions()), 0)
    );
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::volScalarField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::epsilon() const
{
    return volScalarField::New
    (
        IOobject::groupName("epsilon", this->alphaRhoPhi_.group()),
        this->mesh_,
        dimensionedScalar(sqr(this->U_.dimensions())/dimTime, 0)
    );
}


template<class BasicHFDIBMomentumTransportModel>
Foam::tmp<Foam::volSymmTensorField>
Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::sigma() const
{
    return volSymmTensorField::New
    (
        IOobject::groupName("R", this->alphaRhoPhi_.group()),
        this->mesh_,
        dimensionedSymmTensor(sqr(this->U_.dimensions()), Zero)
    );
}


template<class BasicHFDIBMomentumTransportModel>
void Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::correct()
{
    BasicHFDIBMomentumTransportModel::correct();
}


template<class BasicHFDIBMomentumTransportModel>
void Foam::HFDIBLaminarModel<BasicHFDIBMomentumTransportModel>::
correct(openHFDIBRANS& HFDIBRANS)
{
    BasicHFDIBMomentumTransportModel::correct();
}


// ************************************************************************* //

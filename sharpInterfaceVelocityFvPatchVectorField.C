/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2024 OpenFOAM Foundation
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

#include "sharpInterfaceVelocityFvPatchVectorField.H"
#include "thermophysicalTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "volFields.H"
#include "fieldMapper.H"
#include "mappedFvPatchBaseBase.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

void Foam::sharpInterfaceVelocityFvPatchVectorField::getMomentumData
(
    tmp<scalarField>& mu,
    tmp<scalarField>& sumMuByDelta,
    tmp<vectorField>& sumMuUByDelta
) const
{
    const fluidThermophysicalTransportModel& ttm =
        patch().boundaryMesh().mesh()
       .lookupType<fluidThermophysicalTransportModel>();

    mu = ttm.momentumTransport().nuEff(patch().index()) * ttm.thermo().rho(patch().index());

    // sumMuByDelta = mu*patch().deltaCoeffs();

    // sumMuUByDelta = mu*patch().deltaCoeffs();

    // sumKappaByDeltaNbr = ttm.kappaEff(patch().index())*patch().deltaCoeffs();
    //
    // sumKappaTByDeltaNbr = sumKappaByDeltaNbr()*patchInternalField();

    // qByKappa = sumq/mu();
    //
    // sumq = 0;

    // tmp<scalarField> qCorr(ttm.qCorr(patch().index()));

    // if (qCorr.valid())
    // {
    //     sumq += qCorr;
    // }
}


void Foam::sharpInterfaceVelocityFvPatchVectorField::getNbr
(
    tmp<vectorField>& sumMuUByDeltaNbr,
    tmp<scalarField>& sumMuByDeltaNbr
) const
{
    // const thermophysicalTransportModel& ttm =
    //     patch().boundaryMesh().mesh()
    //    .lookupType<thermophysicalTransportModel>();
    //
    // sumKappaByDeltaNbr = ttm.kappaEff(patch().index())*patch().deltaCoeffs();
    //
    // sumKappaTByDeltaNbr = sumKappaByDeltaNbr()*patchInternalField();

    // qNbr = ttm.qCorr(patch().index());

    const fluidThermophysicalTransportModel& ttm =
        patch().boundaryMesh().mesh()
       .lookupType<fluidThermophysicalTransportModel>();

    sumMuByDeltaNbr = ttm.momentumTransport().nuEff(patch().index()) * ttm.thermo().rho(patch().index())*patch().deltaCoeffs();
    sumMuUByDeltaNbr = sumMuByDeltaNbr()*patchInternalField();

    // sumMuByDelta = mu*patch().deltaCoeffs();
}




void Foam::sharpInterfaceVelocityFvPatchVectorField::add
(
    tmp<vectorField>& result,
    const tmp<vectorField>& field
) const
{
    if (result.valid())
    {
        result.ref() += field;
    }
    else
    {
        if (field.isTmp())
        {
            result = field;
        }
        else
        {
            result = field().clone();
        }
    }
}

void Foam::sharpInterfaceVelocityFvPatchVectorField::add
(
    tmp<scalarField>& result,
    const tmp<scalarField>& field
) const
{
    if (result.valid())
    {
        result.ref() += field;
    }
    else
    {
        if (field.isTmp())
        {
            result = field;
        }
        else
        {
            result = field().clone();
        }
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sharpInterfaceVelocityFvPatchVectorField::
sharpInterfaceVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchVectorField(p, iF, dict, false),
    // TnbrName_(dict.lookupOrDefault<word>("Tnbr", "T")),
    // qrNbrName_(dict.lookupOrDefault<word>("qrNbr", "none")),
    // qrName_(dict.lookupOrDefault<word>("qr", "none")),
    // thicknessLayers_(0),
    // kappaLayers_(0),
    // qs_(),
    // Qs_(0),
    // wallKappaByDelta_(0)
    dHvap_(1e16)
{
    mappedPatchBaseBase::validateMapForField
    (
        *this,
        iF,
        dict,
        mappedPatchBaseBase::from::differentPatch
    );

    // if (dict.found("thicknessLayers"))
    // {
    //     dict.lookup("thicknessLayers") >> thicknessLayers_;
    //     dict.lookup("kappaLayers") >> kappaLayers_;
    //
    //     if (thicknessLayers_.size() > 0)
    //     {
    //         // Calculate effective thermal resistance by harmonic averaging
    //         forAll(thicknessLayers_, i)
    //         {
    //             wallKappaByDelta_ += thicknessLayers_[i]/kappaLayers_[i];
    //         }
    //         wallKappaByDelta_ = 1/wallKappaByDelta_;
    //     }
    // }
    //
    // if (dict.found("qs"))
    // {
    //     if (dict.found("Qs"))
    //     {
    //         FatalIOErrorInFunction(dict)
    //             << "Either qs or Qs should be specified, not both"
    //             << exit(FatalIOError);
    //     }
    //
    //     qs_ = new scalarField("qs", dimPower/dimTime, dict, p.size());
    // }
    // else if (dict.found("Qs"))
    // {
    //     Qs_ = dict.lookup<scalar>("Qs");
    //     qs_ = new scalarField(p.size(), Qs_/gSum(patch().magSf()));
    // }

    if (dict.found("dHvap"))
    {
        dHvap_ = dict.lookup<scalar>("dHvap");
    }

    fvPatchVectorField::operator=
    (
        vectorField("value", iF.dimensions(), dict, p.size())
    );

    if (dict.found("refValue"))
    {
        // Full restart
        refValue() = vectorField("refValue", iF.dimensions(), dict, p.size());
        refGrad() =
            vectorField
            (
                "refGradient",
                iF.dimensions()/dimLength,
                dict,
                p.size()
            );
        valueFraction() =
            scalarField("valueFraction", unitFraction, dict, p.size());
    }
    else
    {
        // Start from user entered data. Assume fixedValue.
        refValue() = *this;
        refGrad() = Zero;
        valueFraction() = 1;
    }
}


Foam::sharpInterfaceVelocityFvPatchVectorField::
sharpInterfaceVelocityFvPatchVectorField
(
    const sharpInterfaceVelocityFvPatchVectorField& psf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fieldMapper& mapper
)
:
    mixedFvPatchVectorField(psf, p, iF, mapper),
    // TnbrName_(psf.TnbrName_),
    // qrNbrName_(psf.qrNbrName_),
    // qrName_(psf.qrName_),
    // thicknessLayers_(psf.thicknessLayers_),
    // kappaLayers_(psf.kappaLayers_),
    // qs_(psf.qs_.valid() ? new scalarField(p.size()) : nullptr),
    // Qs_(psf.Qs_),
    // wallKappaByDelta_(psf.wallKappaByDelta_)
    dHvap_(1e16)
{
    map(psf, mapper);
}


Foam::sharpInterfaceVelocityFvPatchVectorField::
sharpInterfaceVelocityFvPatchVectorField
(
    const sharpInterfaceVelocityFvPatchVectorField& psf,
    const DimensionedField<vector, volMesh>& iF
)
:
    mixedFvPatchVectorField(psf, iF),
    // TnbrName_(psf.TnbrName_),
    // qrNbrName_(psf.qrNbrName_),
    // qrName_(psf.qrName_),
    // thicknessLayers_(psf.thicknessLayers_),
    // kappaLayers_(psf.kappaLayers_),
    // qs_(psf.qs_, false),
    // Qs_(psf.Qs_),
    // wallKappaByDelta_(psf.wallKappaByDelta_)
    dHvap_(1e16)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::sharpInterfaceVelocityFvPatchVectorField::map
(
    const sharpInterfaceVelocityFvPatchVectorField& ptf,
    const fieldMapper& mapper
)
{
    // Unmapped faces are considered zero-gradient/adiabatic
    mapper(*this, ptf, [&](){ return patchInternalField(); });
    mapper(refValue(), ptf.refValue(), [&](){ return patchInternalField(); });
    mapper(refGrad(), ptf.refGrad(), vector(0,0,0));
    mapper(valueFraction(), ptf.valueFraction(), scalar(0));

    // // Map the heat flux, if present
    // if (ptf.qs_.valid())
    // {
    //     mapper(qs_(), ptf.qs_());
    // }
}


void Foam::sharpInterfaceVelocityFvPatchVectorField::map
(
    const fvPatchVectorField& ptf,
    const fieldMapper& mapper
)
{
    map(refCast<const sharpInterfaceVelocityFvPatchVectorField>(ptf), mapper);
}


void Foam::sharpInterfaceVelocityFvPatchVectorField::reset
(
    const fvPatchVectorField& ptf
)
{
    mixedFvPatchVectorField::reset(ptf);

    const sharpInterfaceVelocityFvPatchVectorField& tiptf =
        refCast<const sharpInterfaceVelocityFvPatchVectorField>(ptf);

    // if (tiptf.qs_.valid())
    // {
    //     qs_().reset(tiptf.qs_());
    // }
}


void Foam::sharpInterfaceVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // Since we're inside initEvaluate/evaluate there might be processor
    // comms underway. Change the tag we use.
    int oldTag = UPstream::msgType();
    UPstream::msgType() = oldTag + 1;

    // Get the mapper and the neighbouring patch
    const mappedFvPatchBaseBase& mapper =
        mappedFvPatchBaseBase::getMap(patch());
    const fvPatch& patchNbr = mapper.nbrFvPatch();

    const fvPatchVectorField& UpNbr =
        // patchNbr.lookupPatchField<volScalarField, scalar>(TnbrName_);
        patchNbr.lookupPatchField<volVectorField, vector>("U");

    if (!isA<sharpInterfaceVelocityFvPatchVectorField>(UpNbr))
    {
        FatalErrorInFunction
            << "Patch field for " << internalField().name() << " on "
            << this->patch().name() << " is of type "
            << sharpInterfaceVelocityFvPatchVectorField::typeName
            << endl << "The neighbouring patch field "
            << internalField().name() << " on "
            << patchNbr.name() << " is required to be the same, but is "
            << "currently of type " << UpNbr.type() << exit(FatalError);
    }

    const sharpInterfaceVelocityFvPatchVectorField& coupledTemperatureNbr =
        refCast<const sharpInterfaceVelocityFvPatchVectorField>(UpNbr);

    // scalarField sumq(size(), 0);

    // if (qs_.valid())
    // {
    //     sumq += qs_();
    // }
    //
    // if (qrName_ != "none")
    // {
    //     sumq += patch().lookupPatchField<volScalarField, scalar>(qrName_);
    // }
    //
    // if (qrNbrName_ != "none")
    // {
    //     sumq += mapper.fromNeighbour
    //     (
    //         patchNbr.lookupPatchField<volScalarField, scalar>(qrNbrName_)
    //     );
    // }

    tmp<scalarField> mu;
    tmp<vectorField> sumMuUByDelta_;
    tmp<scalarField> sumMuByDelta_;
    tmp<vectorField> sumMuUByDelta;
    tmp<scalarField> sumMuByDelta;

    // // q = alpha.this*sumq
    getMomentumData(mu, sumMuByDelta_, sumMuUByDelta_);

    // Add neighbour contributions
    // {
        tmp<vectorField> sumMuUByDeltaNbr;
        tmp<scalarField> sumMuByDeltaNbr;
        tmp<scalarField> qNbr;

        // if (wallKappaByDelta_ == 0)
        // {
            coupledTemperatureNbr.getNbr
            (
                sumMuUByDeltaNbr,
                sumMuByDeltaNbr
            );

            add(sumMuUByDelta, mapper.fromNeighbour(sumMuUByDeltaNbr));
            add(sumMuByDelta, mapper.fromNeighbour(sumMuByDeltaNbr));
        // }
        // else
        // {
        //     // Get the neighbour wall temperature and flux correction
        //     tmp<scalarField> TwNbr;
        //     coupledTemperatureNbr.getNbr(TwNbr, qNbr);
        //
        //     add(sumKappaByDelta, scalarField(size(), wallKappaByDelta_));
        //     add
        //     (
        //         sumKappaTByDelta,
        //         wallKappaByDelta_*mapper.fromNeighbour(TwNbr)
        //     );
        // }
        //
        // if (qNbr.valid())
        // {
        //     sumq += mapper.fromNeighbour(qNbr);
        // }
    // }

    // const tmp<scalarField>& neighMuDelta(mapper.fromNeighbour(sumMuByDeltaNbr));

    // this->valueFraction() =
    //     sumMuByDelta()/(mu()*patch().deltaCoeffs() + sumMuByDelta());
    //
    // this->refValue() = sumMuUByDelta()/sumMuByDelta();
    //
    // this->refGrad() = vector(0, 0, 0);

    this->valueFraction() =
        -sumMuByDelta()/(mu()*patch().deltaCoeffs() - sumMuByDelta());

    this->refValue() = sumMuUByDelta()/sumMuByDelta();

    this->refValue().component(1) = mu()*patch().deltaCoeffs() / sumMuByDelta() * sumMuUByDelta().component(1)/sumMuByDelta();

    this->refGrad() = vector(0, 0, 0);

    mixedFvPatchVectorField::updateCoeffs();

    if (true)
    {

        
        const scalar tau = gSum(mu()*patch().magSf()*snGrad()&vector(0, 1, 0));

        Info<< patch().boundaryMesh().mesh().name() << ':'
            << patch().name() << ':'
            << this->internalField().name() << " <- "
            << mapper.nbrMesh().name() << ':'
            << patchNbr.name() << ':'
            << this->internalField().name() << " :"
            << " U "
            << " min:" << gMin(*this)
            << " max:" << gMax(*this)
            << " avg:" << gAverage(*this)
            << " tau:" << tau
            << endl;
    }

    // Restore tag
    UPstream::msgType() = oldTag;
}


void Foam::sharpInterfaceVelocityFvPatchVectorField::write
(
    Ostream& os
) const
{
    mixedFvPatchVectorField::write(os);

    // writeEntryIfDifferent<word>(os, "Tnbr", "T", TnbrName_);
    // writeEntryIfDifferent<word>(os, "qrNbr", "none", qrNbrName_);
    // writeEntryIfDifferent<word>(os, "qr", "none", qrName_);
    //
    // if (Qs_ != 0)
    // {
    //     writeEntry(os, "Qs", Qs_);
    // }
    // else if (qs_.valid())
    // {
    //     writeEntry(os, "qs", qs_());
    // }
    //
    // if (thicknessLayers_.size())
    // {
    //     writeEntry(os, "thicknessLayers", thicknessLayers_);
    //     writeEntry(os, "kappaLayers", kappaLayers_);
    // }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        sharpInterfaceVelocityFvPatchVectorField
    );

    // addBackwardCompatibleToRunTimeSelectionTable
    // (
    //     fvPatchScalarField,
    //     sharpInterfaceVelocityFvPatchVectorField,
    //     patchMapper,
    //     turbulentTemperatureCoupledBaffleMixed,
    //     "compressible::turbulentTemperatureCoupledBaffleMixed"
    // );
    //
    // addBackwardCompatibleToRunTimeSelectionTable
    // (
    //     fvPatchScalarField,
    //     sharpInterfaceVelocityFvPatchVectorField,
    //     dictionary,
    //     turbulentTemperatureCoupledBaffleMixed,
    //     "compressible::turbulentTemperatureCoupledBaffleMixed"
    // );
    //
    //
    // addBackwardCompatibleToRunTimeSelectionTable
    // (
    //     fvPatchScalarField,
    //     sharpInterfaceVelocityFvPatchVectorField,
    //     patchMapper,
    //     turbulentTemperatureRadCoupledMixed,
    //     "compressible::turbulentTemperatureRadCoupledMixed"
    // );
    //
    // addBackwardCompatibleToRunTimeSelectionTable
    // (
    //     fvPatchScalarField,
    //     sharpInterfaceVelocityFvPatchVectorField,
    //     dictionary,
    //     turbulentTemperatureRadCoupledMixed,
    //     "compressible::turbulentTemperatureRadCoupledMixed"
    // );
}


// ************************************************************************* //

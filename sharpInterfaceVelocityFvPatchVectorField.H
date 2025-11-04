/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2023 OpenFOAM Foundation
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

Class
    Foam::sharpInterfaceVelocityFvPatchVectorField

Description
    Mixed boundary condition for temperature, to be used for heat-transfer
    with another region in a CHT case.  Optional thin wall material layer
    resistances can be specified through thicknessLayers and kappaLayers
    entries.

    Specifies gradient and temperature such that the equations are the same
    on both sides:
      - refGradient = qs_/kappa
      - refValue = neighbour value
      - valueFraction = kappaByDeltaNbr/(kappaByDeltaNbr + kappaByDelta)

    where kappaByDelta is heat-transfer coefficient kappa*deltaCoeffs
    and qs is the optional source heat flux.

Usage
    \table
        Property     | Description             | Required    | Default value
        Tnbr         | name of the field       | no          | T
        thicknessLayers | list of thicknesses per layer [m] | no |
        kappaLayers  | list of thermal conductivities per layer [W/m/K] | no |
        qs           | Optional source heat flux [W/m^2] | no | 0
        Qs           | Optional heat source [W]          | no | 0
        qrNbr        | name of the radiative flux in the nbr region | no | none
        qr           | name of the radiative flux in this region | no | none
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            sharpInterfaceVelocity;
        thicknessLayers (0.1 0.2 0.3 0.4); // Optional wall layer thicknesses
        kappaLayers     (1 2 3 4); // Optional wall layer conductivities
        qs              uniform 100;    // Optional source heat flux [W/m^2]
        value           uniform 300;
    }
    \endverbatim

    Needs to be on underlying mapped(Wall)FvPatch.

    The patch thermal conductivity \c kappa is obtained from the region
    thermophysicalTransportModel so that this boundary condition can be applied
    directly to either fluid or solid regions.

    Note that in order to provide an optional heat source either qs or Qs
    should be specified, not both.

SourceFiles
    sharpInterfaceVelocityFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef sharpInterfaceVelocityFvPatchVectorField_H
#define sharpInterfaceVelocityFvPatchVectorField_H

#include "mixedFvPatchFields.H"
#include "scalarField.H"
#include "vectorField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// scalar LARGE = 1e15;

/*---------------------------------------------------------------------------*\
            Class sharpInterfaceVelocityFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class sharpInterfaceVelocityFvPatchVectorField
:
    public mixedFvPatchVectorField
{
    // Private Data

        // //- Name of field on the neighbour region
        // const word TnbrName_;
        //
        // //- Name of the radiative heat flux in the neighbor region
        // const word qrNbrName_;
        //
        // //- Name of the radiative heat flux in local region
        // const word qrName_;
        //
        // //- Thickness of wall layers
        // scalarList thicknessLayers_;
        //
        // //- Conductivity of wall layers
        // scalarList kappaLayers_;
        //
        // //- Optional source heat flux [W/m^2]
        // autoPtr<scalarField> qs_;
        //
        // //- Optional heat source [W]
        // scalar Qs_;
        //
        // //- Optional wall material conductivity/thickness
        // scalar wallKappaByDelta_;

        //- Optional wall material conductivity/thickness
        scalar dHvap_;



protected:

    // Protected Member Functions

        //- Get the patch kappa, kappa*Tc/delta and kappa/delta and also the
        //  heat-flux obtained from the sum heat-flux provided
        virtual void getMomentumData
        (
            tmp<scalarField>& mu,
            tmp<scalarField>& sumMuByDelta,
            tmp<vectorField>& sumMuUByDelta
        ) const;

        //- Get the neighbour patch kappa*Tc/delta and kappa/delta
        //  and the heat-flux correction
        virtual void getNbr
        (
            tmp<vectorField>& sumMuUByDeltaNbr,
            tmp<scalarField>& sumMuByDeltaNbr
        ) const;


        //- Add field to result which may have not been previously set
        void add
        (
            tmp<vectorField>& result,
            const tmp<vectorField>& field
        ) const;

        void add
        (
            tmp<scalarField>& result,
            const tmp<scalarField>& field
        ) const;

public:

    //- Runtime type information
    TypeName("sharpInterfaceVelocity");


    // Constructors

        //- Construct from patch, internal field and dictionary
        sharpInterfaceVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  sharpInterfaceVelocityFvPatchVectorField onto a
        //  new patch
        sharpInterfaceVelocityFvPatchVectorField
        (
            const sharpInterfaceVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fieldMapper&
        );

        //- Construct as copy setting internal field reference
        sharpInterfaceVelocityFvPatchVectorField
        (
            const sharpInterfaceVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new sharpInterfaceVelocityFvPatchVectorField
                (
                    *this,
                    iF
                )
            );
        }


    // Member Functions

        // Mapping functions

            //- Map the given fvPatchField onto this fvPatchField
            void map
            (
                const sharpInterfaceVelocityFvPatchVectorField&,
                const fieldMapper&
            );

            //- Map the given fvPatchField onto this fvPatchField
            virtual void map(const fvPatchVectorField&, const fieldMapper&);

            //- Reset the fvPatchField to the given fvPatchField
            //  Used for mesh to mesh mapping
            virtual void reset(const fvPatchVectorField&);


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        // I-O

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

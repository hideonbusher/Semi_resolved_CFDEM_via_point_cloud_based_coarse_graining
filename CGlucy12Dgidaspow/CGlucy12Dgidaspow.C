/*---------------------------------------------------------------------------*\
    CFDEMcoupling - Open Source CFD-DEM coupling

    CFDEMcoupling is part of the CFDEMproject
    www.cfdem.com
                                Christoph Goniva, christoph.goniva@cfdem.com
                                Copyright 2009-2012 JKU Linz
                                Copyright 2012-     DCS Computing GmbH, Linz
-------------------------------------------------------------------------------
License
    This file is part of CFDEMcoupling.

    CFDEMcoupling is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    CFDEMcoupling is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with CFDEMcoupling; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Description
    This code is designed to realize coupled CFD-DEM simulations using LIGGGHTS
    and OpenFOAM(R). Note: this code is not part of OpenFOAM(R) (see DISCLAIMER).
\*---------------------------------------------------------------------------*/

#include "error.H"

#include "CGlucy12Dgidaspow.H"
#include "addToRunTimeSelectionTable.H"
#include "CGDragExchange.H"
//#include "averagingModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(CGlucy12Dgidaspow, 0);

addToRunTimeSelectionTable
(
    forceModel,
    CGlucy12Dgidaspow,
    dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
CGlucy12Dgidaspow::CGlucy12Dgidaspow
(
    const dictionary& dict,
    cfdemCloud& sm
)
:
    forceModel(dict,sm),
    propsDict_(dict.subDict(typeName + "Props")),
    velFieldName_(propsDict_.lookup("velFieldName")),
    U_(sm.mesh().lookupObject<volVectorField> (velFieldName_)),
	//Urelate_(sm.mesh().lookupObject<volVectorField> (velFieldName_)),//add by lyx cg相对速度场
	//Uparticlecgpp_(sm.mesh().lookupObject<volVectorField> (velFieldName_)),//add by lyx cg速度场
	//Jparticlecgpp_(sm.mesh(),dimensionedVector("zero", dimensionSet(1,1,-1,0,0), vector(0,0,0))), // add by lyx cg动量场	
	//roucgpp_(sm.mesh().lookupObject<volScalarField> (voidfractionFieldName_)),//add by lyx cg密度场
	voidfractionFieldName_(propsDict_.lookup("voidfractionFieldName")),
    voidfraction_(sm.mesh().lookupObject<volScalarField> (voidfractionFieldName_)),//voidfractionFieldName是读取了couplingproperties文件里的CGlucy12Dgidaspowprops定义的vodifraction场
	//voidfractioncgpp_(sm.mesh().lookupObject<volScalarField> (voidfractionFieldName_)),//add by lyx cg孔隙场
    phi_(propsDict_.lookupOrDefault<scalar>("phi",1.)),
    UsFieldName_(propsDict_.lookup("granVelFieldName")),
    UsField_(sm.mesh().lookupObject<volVectorField> (UsFieldName_)),
	switchingVoidfraction_(0.8)
{
    //Append the field names to be probed
    // suppress particle probe
    if (probeIt_ && propsDict_.found("suppressProbe"))
        probeIt_=!Switch(propsDict_.lookup("suppressProbe"));
    if(probeIt_)
    {
        particleCloud_.probeM().initialize(typeName, typeName+".logDat");
        particleCloud_.probeM().vectorFields_.append("dragForce"); //first entry must  be the force
        particleCloud_.probeM().vectorFields_.append("Urel");
        particleCloud_.probeM().scalarFields_.append("Rep");
        particleCloud_.probeM().scalarFields_.append("betaP");
        particleCloud_.probeM().scalarFields_.append("voidfraction");
        particleCloud_.probeM().writeHeader();
    }

    // init force sub model
    setForceSubModels(propsDict_);
    // define switches which can be read from dict
    forceSubM(0).setSwitchesList(0,true); // activate treatExplicit switch
    forceSubM(0).setSwitchesList(2,true); // activate implDEM switch
    forceSubM(0).setSwitchesList(3,true); // activate search for verbose switch
    forceSubM(0).setSwitchesList(4,true); // activate search for interpolate switch
    forceSubM(0).setSwitchesList(8,true); // activate scalarViscosity switch

    // read those switches defined above, if provided in dict
    for (int iFSub=0;iFSub<nrForceSubModels();iFSub++)
    {
        forceSubM(iFSub).readSwitches();
        CGDragExchange::setupCommunication(forceSubM(iFSub), 0);
    }

    particleCloud_.checkCG(true);

    if (propsDict_.found("switchingVoidfraction"))
        switchingVoidfraction_ = readScalar(propsDict_.lookup("switchingVoidfraction"));  
}
// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

CGlucy12Dgidaspow::~CGlucy12Dgidaspow()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void CGlucy12Dgidaspow::setForce() const
{

    const volScalarField& rhoField = forceSubM(0).rhoField();
    #if defined(version24Dev)
       // there seems to have been a change in the return value of 
       // particleCloud_.turbulence().nu() used by forceSubM(0).nuField();
       const volScalarField& nufField = particleCloud_.turbulence().nu();
    #else
        const volScalarField& nufField = forceSubM(0).nuField();
    #endif


    //update force submodels to prepare for loop
    for (int iFSub=0;iFSub<nrForceSubModels();iFSub++)
        forceSubM(iFSub).preParticleLoop(forceSubM(iFSub).verbose());

    vector position(0,0,0);
    scalar voidfraction(1);
    vector Ufluid(0,0,0);
    vector drag(0,0,0);
    label cellI=0;

    vector Us(0,0,0);
    vector Ur(0,0,0);
    scalar ds(0);
    scalar dParcel(0);
    scalar nuf(0);
    scalar rho(0);
    scalar magUr(0);
    scalar Rep(0);
    scalar Vs(0);
    scalar localPhiP(0);
    scalar CdMagUrLag(0);       //Cd of the very particle
    scalar betaP(0);             //momentum exchange of the very particle
    scalar voidfractionn(0);
    vector dragExplicit(0,0,0);
    scalar dragCoefficient(0);

    #include "resetVoidfractionInterpolator.H"
    #include "resetUInterpolator.H"
    #include "setupProbeModel.H"

    CGDragExchange exchange
    (
        particleCloud_, *this, U_, voidfraction_, CGDragExchange::cellDistance12D
    );
    for (label index = 0; index < particleCloud_.numberOfParticles(); ++index)
    {
        cellI = particleCloud_.cellIDs()[index][0];
        drag = dragExplicit = Ufluid = vector::zero;
        dragCoefficient = 0;

        // Only the centre owner evaluates the drag and returns it to DEM.
        if (cellI >= 0)
        {
            Us = particleCloud_.velocity(index);
            ds = 2*particleCloud_.radius(index);
            dParcel = ds;
            forceSubM(0).scaleDia(ds, index);
            rho = rhoField[cellI];
            nuf = nufField[cellI];
            position = particleCloud_.position(index);
            voidfraction = voidfractionInterpolator_().interpolate(position, cellI);
            vector interpolatedU;
            exchange.interpolate(index, interpolatedU, voidfractionn, ds);
            Ur = interpolatedU - Us;
            // Legacy coupling uses the interpolated velocity only for slip.
            if (exchange.unstructured()) Ufluid = interpolatedU;
            if (voidfractionn < 0.05) voidfractionn = 0.05;
            if (voidfractionn > 1) voidfractionn = 1;

            //Update any scalar or vector quantity
            for (int iFSub=0;iFSub<nrForceSubModels();iFSub++)
                  forceSubM(iFSub).update(  index,
                                            cellI,
                                            ds,
                                            Ufluid,
                                            Us,
                                            nuf,
                                            rho,
                                            forceSubM(0).verbose()
                                         );

            Vs = ds*ds*ds*M_PI/6;
            magUr = mag(Ur);
            Rep=0.0;
            localPhiP = 1.0f-voidfractionn+SMALL;

            // calc particle's drag coefficient (i.e., Force per unit slip velocity and per m³ PARTICLE)
            if(voidfractionn > switchingVoidfraction_) //dilute
            {
                Rep=ds*voidfractionn*magUr/(nuf+SMALL);
                CdMagUrLag = (24.0*nuf/(ds*voidfractionn)) //1/magUr missing here, but compensated in expression for betaP!
                             *(scalar(1.0)+0.15*Foam::pow(Rep, 0.687));

                betaP = 0.75*(                                  //this is betaP = beta / localPhiP!
                                        rho*voidfractionn*CdMagUrLag
                                      /
                                        (ds*Foam::pow(voidfractionn,2.65))
                                      );
            }
            else  //dense
            {
                betaP = (150 * localPhiP*nuf*rho)          //this is betaP = beta / localPhiP!
                         /  (voidfractionn*ds*phi_*ds*phi_)
                        +
                          (1.75 * magUr * rho)
                         /((ds*phi_));
            }

            // calc particle's drag
            dragCoefficient = Vs*betaP;
            if (modelType_=="B")
                dragCoefficient /= voidfractionn;

            CGDragExchange::scaleCoeff(forceSubM(0), dragCoefficient, dParcel, Rep, index);
            drag = dragCoefficient * Ur;

            // explicitCorr
            for (int iFSub=0;iFSub<nrForceSubModels();iFSub++)
                forceSubM(iFSub).explicitCorr( drag,
                                               dragExplicit,
                                               dragCoefficient,
                                               Ufluid, U_[cellI], Us, UsField_[cellI],
                                               forceSubM(iFSub).verbose()
                                             );

            //Set value fields and write the probe
            if(probeIt_)
            {
                #include "setupProbeModelfields.H"
                // Note: for other than ext one could use vValues.append(x)
                // instead of setSize
                vValues.setSize(vValues.size()+1, drag);           //first entry must the be the force
                vValues.setSize(vValues.size()+1, Ur);
                sValues.setSize(sValues.size()+1, Rep);
                sValues.setSize(sValues.size()+1, betaP);
                sValues.setSize(sValues.size()+1, voidfraction);
                particleCloud_.probeM().writeProbe(index, sValues, vValues);
            }
        }

        // write particle based data to global array
        forceSubM(0).partToArray(index,drag,dragExplicit,Ufluid,dragCoefficient);
    }
    exchange.distributeCFDForces();
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

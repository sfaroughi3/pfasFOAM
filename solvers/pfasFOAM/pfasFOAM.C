/*---------------------------------------------------------------------------*\
  Project: pfasFOAM / solvers/pfasFOAM

  Copyright (C) 2026 Energy & Intelligence Lab (Eilab) - University of Utah

  Authors: Nicholas T. Baker & Salah A. Faroughi
  Affiliation: Eilab - University of Utah

  Description:
      Transient solver for the Richards equation coupled with PFAS transport
      (aqueous, sorbed and air-water interface phases).

  License:
      SPDX-License-Identifier: GPL-3.0-or-later

      This file is part of pfasFOAM.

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
    pfasFOAM

  Previous license:
      Copyright (C) Toulouse INP, Pierre Horgue
      This file is part of porousMultiphaseFoam, an extension of OpenFOAM
      developed by Pierre Horgue (phorgue@imft.fr) and dedicated to multiphase
      flows through porous media.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "incompressiblePhase.H"
#include "twophasePorousMediumModel.H"
#include "capillarityModel.H"
#include "relativePermeabilityModel.H"
#include "dispersionModel.H"
#include "sourceEventFile.H"
#include "outputEventFile.H"
#include "patchEventFile.H"
#include "eventInfiltration.H"
#include "eventFlux.H"
#include "timestepManager.H"
#include "pfasTime.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "../headerPFAS.H"
    //- Time with rewind-safe write bookkeeping (see pfasTime.H)
    Foam::Info<< "Create time\n" << Foam::endl;
    Foam::pfasTime runTime(Foam::Time::controlDictName, args);
    #include "createMesh.H"
    #include "readGravitationalAcceleration.H"
    #include "createFields.H"
    #include "readPicardNewtonControls.H"
    #include "readTimeControls.H"
    #include "createthetaFields.H"
    #include "readEvent.H"
    #include "readForcing.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;
    bool steady = false;
    label iterPicard=0;
    label iterNewton=0;
    label iterPFAS=0;
    scalar deltahIter = 1;
    scalar hEqnResidual = 1.00001;
    scalar PFASResidual = 1.00001;
    scalar hEqnRes = 1.00001;

    while (runTime.run())
    {
        if (eventIsPresent_water)  event_water.updateIndex(runTime.value() + eventTimeTolerance);
        forAll(patchEventList,patchEventi) patchEventList[patchEventi]->updateIndex(runTime.value() + eventTimeTolerance);
        #include "setDeltaT.H"

        runTime.storeWriteState();
        runTime++;

noConvergence :
        Info << "Time = " << runTime.timeName() << nl << endl;

        //- Compute source term
        #include "computeSourceTerm.H"
        #include "updateProperties.H"
        deltahIter = 1;
        hEqnResidual = 1.00001;
        PFASResidual = 1.00001;
        hEqnRes = 1.00001;

        //- 1) Richard's equation (Picard loop)
        iterPicard = 0;
        while (hEqnResidual > tolerancePicard && iterPicard != maxIterPicard )
        {
            iterPicard++;
            #include "hEqnPicard.H"
            if (deltahIter > 1e6)
            {
                //  Exit early in case of floating point error
                iterPicard = maxIterPicard;
                break;
            }
            #include "updateProperties.H"
            Info << "Picard iteration " << iterPicard << ": max(deltah) = " << deltahIter << ", residual = " << hEqnRes << endl;
            if (hEqnResidual > 1e9 || hEqnRes > 1e9)
            {
                iterPicard = maxIterPicard;
                break;
            }
        }
        if ( hEqnResidual > tolerancePicard )
        {
            Info << endl;
            if (adjustTimeStep) Warning() << " Max iteration reached in Picard loop, reducing time step by factor dTFactDecrease" << nl << endl;
            else FatalErrorIn("pfasFOAM.C") << "Non-convergence of Picard algorithm with fixed timestep => Decrease the time step or increase tolerance" << exit(FatalError);
            #include "rewindTime.H"
            goto noConvergence;
        }
        //--- 2) Newton loop
        iterNewton = 0;
        while ( hEqnResidual > toleranceNewton && iterNewton != maxIterNewton)
        {
            iterNewton++;
            #include "hEqnNewton.H"
            if (deltahIter > 1e6)
            {
                //  Exit early for floating point errors and to rewind time
                iterNewton = maxIterNewton;
                break;
            }
            #include "checkResidual.H"
            Info << "Newton iteration " << iterNewton << ": max(deltah) = " << deltahIter << ", residual = " << hEqnResidual << endl;
            if (hEqnResidual > 1e9 || hEqnRes > 1e9)
            {
                iterNewton = maxIterNewton;
                break;
            }
        }
        if ( hEqnResidual > toleranceNewton )
        {
            Info << endl;
            if (adjustTimeStep) Warning() <<  " Max iteration reached in Newton loop, reducing time step by factor dTFactDecrease" << nl << endl;
            else FatalErrorIn("groundwaterFoam.C") << "Non-convergence of Newton algorithm with fixed timestep => Decrease the time step or increase tolerance" << exit(FatalError);
            #include "rewindTime.H"
            goto noConvergence;
        }

        //--- Compute variations
        dtManager.updateDerivatives();
        scalarField dtheta_tmp = mag(theta.internalField()-theta.oldTime().internalField());
        scalar dtheta = gMax(dtheta_tmp);

        Info << "Saturation theta: " << " Min(theta) = " << gMin(theta.internalField()) << " Max(theta) = " << gMax(theta.internalField()) << " dthetamax = " << dtheta << endl;
        Info << "Head pressure h: " << " Min(h) = " << gMin(h.internalField()) << " Max(h) = " << gMax(h.internalField())  << endl;

        //- 3) scalar transport
        iterPFAS = 0;
        while ( PFASResidual > tolerancePFAS && iterPFAS != maxIterPFAS)
        {
            #include "CEqn.H"
            iterPFAS ++;
            Info << "PFAS iteration " << iterPFAS << ", residual = " << PFASResidual << endl;
        }
        if (PFASResidual > tolerancePFAS)
        {
            Info << endl;
            if (adjustTimeStep) Warning() <<  " Max iteration reached in Concentration loop, reducing time step by factor dTFactDecrease" << nl << endl;
            else FatalErrorIn("groundwaterTrasnportFoamPFAS.C") << "Non-convergence of Concentration algorithm with fixed timestep => Decrease the time step or increase tolerance" << exit(FatalError);
            #include "rewindCTime.H"
            goto noConvergence;
        }
        dtManagerC.updateDerivatives();
        //- C and water mass balance computation
        #include "computeMassBalance.H"
        #include "eventWrite.H"
        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //

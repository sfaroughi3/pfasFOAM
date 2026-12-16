if(adjustTimeStep)
{
    //- in case of non convergence of the Picard or Newton  algorithm
    if (iterPicard == maxIterPicard+1 || iterNewton == maxIterNewton+1 || iterPFAS == maxIterPFAS+1)
    {
        runTime.setDeltaT(max(minDeltaT, dTFactDecrease*runTime.deltaTValue()));
    }
    else
    {
        //- h-variation control
        scalar dtForh = dtManager.computeTimestep();

        //- C-variation control
        scalar dtForC = dtManagerC.computeTimestep();
        //- set minimal delta t
        runTime.setDeltaT
            (
                max(
                    minDeltaT,
                    min(
                        min(dtForh, dtForC),
                        min(1.2*runTime.deltaTValue(), maxDeltaT)
                    )
                )
            );
        if (min(dtForh,dtForC ) == dtForh)
        {
            Info << "h is controlling time step" << endl;
        } else
        {
            Info << "C is controlling time step" << endl;
        }
    }

    //- Patch event starting (stiff boundary condition change)
    //  => time step reduction by dTFactEvent, applied ONCE per time step
    //     even if several event files / patches change at the same date
    //     (e.g. topInject + topNoFlux from waterinjection.dat and
    //      topInject from cflux.dat all change at the same date).
    {
        bool newPatchEventStarted = false;

        forAll(patchEventList, patchEventi)
        {
            const label it = label(patchEventList[patchEventi]->iterator());

            if (it != patchEventIteratorOld[patchEventi])
            {
                patchEventIteratorOld[patchEventi] = it;
                newPatchEventStarted = true;
                Info << "Patch event " << patchEventList[patchEventi]->name()
                     << " starting" << endl;
            }
        }

        if (newPatchEventStarted)
        {
            Info << "=> reducing time step by factor dTFactEvent = "
                 << dTFactEvent << endl;
            runTime.setDeltaT(max(minDeltaT, dTFactEvent*runTime.deltaTValue()));
        }
    }

    //- Adjust the time step so that a step ends exactly on the next target
    //  time: the next event date (water source event AND all patch events),
    //  the next write time (adjustableRunTime) and endTime.
    //  NOTE: OpenFOAM's own write-time adjustment (inside Time::setDeltaT)
    //  is overwritten by setDeltaTNoAdjust below, so the write time must be
    //  part of the target here, otherwise fields are written at the step
    //  nearest to the write time (e.g. 29999.988405 instead of 30000).
    if (eventTimeTracking)
    {
        const scalar tNow = runTime.value();
        scalar timeOfNextTarget = GREAT;

        if (eventIsPresent_water)
        {
            timeOfNextTarget = min(timeOfNextTarget, event_water.currentEventEndTime());
        }

        forAll(patchEventList, patchEventi)
        {
            timeOfNextTarget = min
            (
                timeOfNextTarget,
                patchEventList[patchEventi]->currentEventEndTime()
            );
        }

        //- next write time (same definition as Time::adjustDeltaT)
        const word writeControlName(runTime.controlDict().lookup("writeControl"));
        if (writeControlName == "adjustableRunTime")
        {
            const scalar writeInterval =
                readScalar(runTime.controlDict().lookup("writeInterval"));
            const scalar tBegin = runTime.beginTime().value();

            if (writeInterval > 0)
            {
                const scalar nWritten =
                    std::floor((tNow - tBegin + eventTimeTolerance)/writeInterval);
                timeOfNextTarget = min
                (
                    timeOfNextTarget,
                    tBegin + (nWritten + 1)*writeInterval
                );
            }
        }

        //- end time
        if (runTime.endTime().value() - tNow > eventTimeTolerance)
        {
            timeOfNextTarget = min(timeOfNextTarget, runTime.endTime().value());
        }

        const scalar timeToNextTarget = timeOfNextTarget - tNow;

        //- currentEventEndTime() returns GREAT once a file is exhausted
        if (timeOfNextTarget < 0.5*GREAT && timeToNextTarget > eventTimeTolerance)
        {
            const scalar nSteps = timeToNextTarget/runTime.deltaTValue();

            if (nSteps < labelMax)
            {
                //- smallest whole number of equal steps that does not exceed
                //  the time step chosen above (never increases deltaT)
                const label nStepsToNextTarget =
                    max(label(1), label(std::ceil(nSteps - 1e-6)));

                runTime.setDeltaTNoAdjust(timeToNextTarget/nStepsToNextTarget);
            }
        }
    }

    Info<< "deltaT = " <<  runTime.deltaTValue() << endl;

}

// ************************************************************************* //

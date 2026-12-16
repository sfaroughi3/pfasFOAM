/*---------------------------------------------------------------------------*\
  pfasTime : Foam::Time with access to the write state, so that a time step
  that is rewound (Picard/Newton/PFAS non-convergence) does not leave
  OpenFOAM's write bookkeeping pointing past the rewound time.

  Problem it fixes (OpenFOAM-9 Time):
    runTime++ sets writeTime_ = true and advances writeTimeIndex_ when the new
    time reaches a write time. rewindTime.H/rewindCTime.H move the time back
    with setTime(), which does NOT undo either. The redone (smaller) step is
    then adjusted towards the *following* write time and the fields are
    written at the end of the redone step (e.g. 9.99786 instead of 10), and
    the intended write time is skipped.

  Usage:
    runTime.storeWriteState();    // just before runTime++
    runTime.restoreWriteState();  // right after rewinding the time value
    runTime.updateWriteState();   // right after setting the redone time value
\*---------------------------------------------------------------------------*/

#ifndef pfasTime_H
#define pfasTime_H

#include "Time.H"

namespace Foam
{

class pfasTime
:
    public Time
{
    //- writeTimeIndex_ before the current runTime++
    label savedWriteTimeIndex_ = 0;

    bool runTimeControlled() const
    {
        return
            writeControl_ == writeControl::runTime
         || writeControl_ == writeControl::adjustableRunTime;
    }

public:

    using Time::Time;

    void storeWriteState()
    {
        savedWriteTimeIndex_ = writeTimeIndex_;
    }

    void restoreWriteState()
    {
        if (runTimeControlled())
        {
            writeTimeIndex_ = savedWriteTimeIndex_;
            writeTime_ = false;
        }
    }

    //- Same write decision as Time::operator++ for the current time value
    void updateWriteState()
    {
        if (runTimeControlled())
        {
            const label writeIndex = label
            (
                ((value() - beginTime_) + 0.5*deltaT_)/writeInterval_
            );

            if (writeIndex > writeTimeIndex_)
            {
                writeTime_ = true;
                writeTimeIndex_ = writeIndex;
            }
        }
    }
};

} // End namespace Foam

#endif

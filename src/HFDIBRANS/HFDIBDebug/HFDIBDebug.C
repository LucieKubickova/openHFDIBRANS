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
    openHFDIBRANS is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License (Version 3) as published
    by the Free Software Foundation.

    openHFDIBRANS is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with openHFDIBRANS. If not, see <http://www.gnu.org/licenses/>.

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*),
    Vít Večerník (2026-*)

\*---------------------------------------------------------------------------*/

#include "OStringStream.H"
#include "OFstream.H"
#include "Pstream.H"
#include "Time.H"
#include "autoPtr.H"

#include "HFDIBDebug.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(HFDIBDebug, 0);
}

namespace
{
    //- Per-processor buffer, recreate after every flush
    autoPtr<OStringStream> bufPtr_;

    //- Shared log file, accessed only by master processor
    autoPtr<OFstream> filePtr_;
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Ostream& HFDIBDebug::stream()
{
    if (!bufPtr_.valid())
    {
        bufPtr_.reset(new OStringStream());
    }

    if (Pstream::parRun())
    {
        bufPtr_()
            << '[' << Pstream::myProcNo() << "] " ;
    }

    return bufPtr_();
}


// ------------------------------------------------------------------------- //

void HFDIBDebug::flush(const Time& runTime)
{
    // Reset the local buffer
    List<string> buffers(Pstream::nProcs());

    if (bufPtr_.valid())
    {
        buffers[Pstream::myProcNo()] = bufPtr_().str();
        bufPtr_.clear();
    }

    Pstream::gatherList(buffers);

    // Continue only on a non-empty master
    if (!Pstream::master())
    {
        return;
    }

    bool empty = true;
    forAll(buffers, proci)
    {
        if (buffers[proci].size())
        {
            empty = false;
            break;
        }
    }

    if (empty)
    {
        return;
    }

    // (Re)set the log file
    if (!filePtr_.valid())
    {
        filePtr_.reset
        (
            new OFstream
            (
                runTime.rootPath()/runTime.globalCaseName()/"log.HFDIBDebug"
            )
        );
    }

    // Flush output from all processors into the log file
    OFstream& os = filePtr_();

    os  << "Time = " << runTime.timeName() << nl;

    forAll(buffers, proci)
    {
        os  << buffers[proci].c_str();
    }

    os.flush();
}


// ************************************************************************* //

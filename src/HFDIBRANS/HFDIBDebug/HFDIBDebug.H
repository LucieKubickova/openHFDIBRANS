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

Class
    Foam::HFDIBDebug

Description

SourceFiles
    HFDIBDebug.C

Contributors
	Federico Municchi (2016),
	Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*),
    Vít Večerník (2026-*)

\*---------------------------------------------------------------------------*/

#ifndef HFDIBDebug_H
#define HFDIBDebug_H

#include "className.H"
#include "Ostream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes
class Time;

/*---------------------------------------------------------------------------*\
                         Class HFDIBDebug Declaration
\*---------------------------------------------------------------------------*/

class HFDIBDebug
{

public:

    //- Register the DebugSwitches entry "HFDIBRANS"
    ClassName("HFDIBRANS");

    //- Topic bits, combined in the switch value
    enum topis
    {
        // lambda generation, stl queries
        GEOM = 1,
        // cut cells
        CUTCELL = 2,
        // interpolation, line interpolation info
        INTERP = 4,
        // boundary conditions
        BC = 8
    };


    // Static Member Functions

        //- Local buffer of this processor
        static Ostream& stream();

        //- Gather all buffers on master and append to output file
        static void flush(const Time& runTime);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Write to debug log if any of the topicBits is set in the switch
#define HFDIBDebugIn(topicBits)                                                \
    if (::Foam::HFDIBDebug::debug & (topicBits))                               \
        ::Foam::HFDIBDebug::stream()                                           \
            << '[' << __FILE__ << ':' << __LINE__ << "] "

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

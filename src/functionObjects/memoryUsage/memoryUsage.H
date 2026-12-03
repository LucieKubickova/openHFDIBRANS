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
    openHFDIBRANS is licensed under the GNU LESSER GENERAL PUBLIC LICENSE
    (LGPL).

    Everyone is permitted to copy and distribute verbatim copies of this
    license document, but changing it is not allowed.

    This version of the GNU Lesser General Public License incorporates the
    terms and conditions of version 3 of the GNU General Public License,
    supplemented by the additional permissions listed below.

    You should have received a copy of the GNU Lesser General Public License
    along with openHFDIBRANS. If not, see
    <http://www.gnu.org/licenses/lgpl.html>.


Class
    Foam::functionObjects::memoryUsage

Description
    Logs the resident memory (RSS) of the running application, summed over
    all processors and the maximum/minimum per processor, to the log and to
    postProcessing/<name>/<startTime>/memoryUsage.dat. Intended for
    detecting memory leaks.

    Values are read from /proc/<pid>/status via Foam::memInfo and are
    given in kB.

    Example of function object specification:
    \verbatim
    memoryUsage1
    {
        type            memoryUsage;
        libs            ("libHFDIBRANSFunctionObjects.so");

        executeControl  timeStep;
        executeInterval 10;
    }
    \endverbatim

Usage
    \table
        Property     | Description                 | Required | Default value
        type         | type name: memoryUsage      | yes      |
        log          | write to standard output    | no       | yes
    \endtable

SourceFiles
    memoryUsage.C

\*---------------------------------------------------------------------------*/

#ifndef memoryUsage_H
#define memoryUsage_H

#include "regionFunctionObject.H"
#include "logFiles.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                          Class memoryUsage Declaration
\*---------------------------------------------------------------------------*/

class memoryUsage
:
    public regionFunctionObject,
    public logFiles
{
protected:

    // Protected Member Functions

        //- Output file header information
        virtual void writeFileHeader(const label i);


public:

    //- Runtime type information
    TypeName("memoryUsage");


    // Constructors

        //- Construct from Time and dictionary
        memoryUsage
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );

        //- Disallow default bitwise copy construction
        memoryUsage(const memoryUsage&) = delete;


    //- Destructor
    virtual ~memoryUsage();


    // Member Functions

        //- Read the memoryUsage data
        virtual bool read(const dictionary&);

        //- Measure and log memory usage
        virtual bool execute();

        //- Do nothing, logging is driven by executeControl
        virtual bool write();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const memoryUsage&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

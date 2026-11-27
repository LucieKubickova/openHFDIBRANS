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

\*---------------------------------------------------------------------------*/

#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "logFiles.H"
#include "memoryUsage.H"
#include "memInfo.H"
#include "Time.H"
#include "addToRunTimeSelectionTable.H"
#include "regionFunctionObject.H"

using namespace Foam;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(memoryUsage, 0);
    addToRunTimeSelectionTable(functionObject, memoryUsage, dictionary);
}
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void functionObjects::memoryUsage::writeFileHeader(const label i)
{
    if (Pstream::master())
    {
        writeHeader(file(), "Memory usage (RSS) [kb]");
        writeCommented(file(), "Time");
        writeTabbed(file(), "total");
        writeTabbed(file(), "maxPerProc");
        writeTabbed(file(), "minPerProc");
        file() << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

functionObjects::memoryUsage::memoryUsage
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    regionFunctionObject(name, runTime, dict),
    logFiles(obr_, name)
{
    read(dict);
    resetName(typeName);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

functionObjects::memoryUsage::~memoryUsage()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool functionObjects::memoryUsage::read(const dictionary& dict)
{
    regionFunctionObject::read(dict);

    log = dict.lookupOrDefault("log", true);

    return true;
}


bool functionObjects::memoryUsage::execute()
{
    const label rss = memInfo().rss();

    const label totalRss = returnReduce(rss, sumOp<label>());
    const label maxRss = returnReduce(rss, maxOp<label>());
    const label minRss = returnReduce(rss, minOp<label>());

    Log << type() << " " << name() << " execute:" << nl
        << "    RSS [kB] total: " << totalRss
        << ", max per proc: " << maxRss
        << ", min per proc: " << minRss << nl << endl;

    logFiles::write();

    if (Pstream::master())
    {
        writeTime(file());
        file()
            << tab << totalRss
            << tab << maxRss
            << tab << minRss
            << endl;
    }

    return true;
}


bool functionObjects::memoryUsage::write()
{
    return true;
}


// ************************************************************************* //

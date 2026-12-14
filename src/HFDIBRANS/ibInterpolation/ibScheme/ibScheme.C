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
    Martin Isoz (2019-*), Martin Šourek (2019-*), Lucie Kubíčková (2021-*)

\*---------------------------------------------------------------------------*/

#include "ibScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(ibScheme, 0);
    defineRunTimeSelectionTable(ibScheme, word);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

ibScheme::ibScheme()
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<ibScheme> ibScheme::New(const word& schemeName)
{
    auto* ctorPtr = wordConstructorTable(schemeName);

    if (!ctorPtr)
    {
        FatalErrorInLookup
        (
            "ibScheme",
            schemeName,
            *wordConstructorTablePtr_
        ) << exit(FatalError);
    }

    return autoPtr<ibScheme>(ctorPtr());

    //~ if (!wordConstructorTablePtr_)
    //~ {
    //~     FatalErrorInFunction
    //~         << "ibScheme table is empty"
    //~         << exit(FatalError);
    //~ }

    //~ wordConstructorTable::iterator cstrIter =
    //~     wordConstructorTablePtr_->find(schemeName);

    //~ if (cstrIter == wordConstructorTablePtr_->end())
    //~ {
    //~     FatalErrorInFunction
    //~         << "Unknown ibScheme " << schemeName << nl << nl
    //~         << "Valid ibSchemes are:" << nl
    //~         << wordConstructorTablePtr_->sortedToc()
    //~         << exit(FatalError);
    //~ }

    //~ return cstrIter()();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

ibScheme::~ibScheme()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

label ibScheme::getIntOrder(List<intPoint>& intPoints)
{
    // prepare label to return
    label intOrderToRtn = 0;

    // loop over interpolation points
    for (label ip = 1; ip < intPoints.size(); ++ip)
    {
        if (intPoints[ip].iProc_ == -1)
        {
            break;
        }
        ++intOrderToRtn;
    }

    return intOrderToRtn;
}


// ************************************************************************* //

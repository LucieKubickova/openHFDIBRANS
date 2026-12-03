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
    if (!wordConstructorTablePtr_)
    {
        FatalErrorInFunction
            << "ibScheme table is empty"
            << exit(FatalError);
    }

    wordConstructorTable::iterator cstrIter =
        wordConstructorTablePtr_->find(schemeName);

    if (cstrIter == wordConstructorTablePtr_->end())
    {
        FatalErrorInFunction
            << "Unknown ibScheme " << schemeName << nl << nl
            << "Valid ibSchemes are:" << nl
            << wordConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return cstrIter()();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

ibScheme::~ibScheme()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

label ibScheme::getIntOrder(List<intPoint>& intPoints)
{
    // prepare label to return
    label intOrderToRtn = 0;

    // // loop over interpolation points
    // forAll(intPoints, ip)
    // {
    //     if(intPoints[ip].iProc_ != -1)
    //     {
    //         ++intOrderToRtn;
    //     }
    // }

    for (label ip = 1; ip < intPoints.size(); ++ip)
    {
        if (intPoints[ip].iProc_ == -1)
        {
            ++intOrderToRtn;
            break;
        }
        ++intOrderToRtn;
    }

    return intOrderToRtn;
}


// ************************************************************************* //

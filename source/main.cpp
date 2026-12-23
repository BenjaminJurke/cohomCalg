////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  main.cpp                                                          +-----------------------+   //
//  ========                                                          | APPLICATION MAIN FILE |   //
//                                                                    +-----------------------+   //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 29.03.2010  File created as main.cpp                                                  //
//                      Contains a fast implementation of the line bundle cohomology algorithm    //
//                      presented in the paper arXiv:1003.5217 [hep-th]                           //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <iostream>
#include <fstream>
#include <sstream>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <set>
#include <sys/types.h>
#include <sys/stat.h>
#include "main.h"
#include "secondarycohom.h"
#include "rationals.h"
#include "koszul.h"
#include "iohandler.h"
#include "platform.h"

using namespace std;


////////////////////////////////////////////////////////////////////////////////////////////////////


#define APP_NAME      "cohomCalg"
#define APP_VERSION   "0.50"
#define APP_AUTHOR    "author: Benjamin Jurke (mail@benjaminjurke.com)" << std::endl << "    Based on the algorithm detailed in arXiv:1003.5217"
#define APP_PLATFORM  APP_TARGET_OS << " " << APP_ARCH


////////////////////////////////////////////////////////////////////////////////////////////////////

static set<string> printedWarnings;

void PrintWarning(const string &text)
{
    if (printedWarnings.insert(text).second) ERR_OUT_PLAIN("WARNING: " << text);
}

vector<char> CBits::cBitsIn16Bits;

void CBits::InitBitCounter()
{
    /* This function initializes the bit counter buffer, by counting the number of bits in all 16-bit
       variables. (Gosh, who remembers the time, when this was ALL of your available memory...?) */

    // Resize the bit buffer
    cBitsIn16Bits.resize((0x1u << 16), 0);

    // And count the bits for all 16-bit variables
    for (unsigned int i=0; i<(0x1u<<16); i++)
    {
       unsigned int count = 0;
       unsigned int n=i;
       while (n)
       {
          count += n & 0x1u;
          n >>= 1;
       }
       cBitsIn16Bits[i] = (char) count;
    }
}

string CBits::IntToBinary(uint64_t x, size_t digits)
{
    /* This functions produces a string containing the lower-end bits of a 64-bit variable up to
       'digits', which are packed into 8-bit packs to ease readability. */

    if ((digits > 0) && (digits <= 64))
    {
        // If we are in range, compute the total length of the output string
        int32_t offset = digits % 8;
        size_t stringlen = digits+digits/8 + (offset == 0 ? -1 : 0);
        string tmp(stringlen, '0');
        uint64_t mask = 0x1ull << (digits-1);

        // Now slide the bit mask over the bits and write a 1 where necessary
        for (int32_t cnt=1,stringpos=0; cnt<=(int32_t) digits; cnt++, stringpos++)
        {
            if (x & mask)
                tmp[stringpos] = '1';

            x <<= 1;
            if(((cnt-offset) % 8 == 0) && (cnt < (int32_t) digits))
                tmp[++stringpos] = ' ';
        }
        return tmp;
    }
    else
    {
        return "";
    }
}

string CBits::IntToBinary(uint64_t x)
{
    /* Returns the bit string containing either 64, 32 or 16 bits depending on numerical value. */

    if (x >= (0x1ull << 32))
        return IntToBinary(x, 64);
    if (x >= (0x1ull << 16))
        return IntToBinary(x, 32);
    return IntToBinary(x, 16);
}


static string SecondsToTime(long long secs)
{
    /* Converts an integral number of seconds properly into days/hours/minutes/seconds. */

    long long days = secs / (60*60*24);
    secs %= 60*60*24;

    long long hours = secs / (60*60);
    secs %= 60*60;

    long long mins = secs / 60;
    secs %= 60;

    string out;
    char buf[64];
    if (days != 0)  { if (days==1)  out += "1 day ";  else { safe_sprintf(buf, sizeof(buf), "%d days ", (int) days); out += buf; } }
    if (hours != 0) { if (hours==1) out += "1 hour "; else { safe_sprintf(buf, sizeof(buf), "%d hours ", (int) hours); out += buf; } }
    if (mins != 0)  { if (mins==1)  out += "1 min ";  else { safe_sprintf(buf, sizeof(buf), "%d mins ", (int) mins); out += buf; } }
    if ((secs != 0) || out.empty())
                    { if (secs==1)  out += "1 sec ";  else { safe_sprintf(buf, sizeof(buf), "%d secs ", (int) secs); out += buf; } }

    out.erase(out.end()-1);
    return out;
}

static string SecondsToTime(double secs)
{
    /* Converts a floating-point number of seconds properly into days/hours/minutes/seconds while
       keeping two digits during the first minute. */

    char buf[256];
    if (secs <= 60.9)
    {
        if (secs == 1.0)
            return "1 second";
        else
            safe_sprintf(buf, sizeof(buf), "%.2f seconds", secs);
    }
    else
        safe_sprintf(buf, sizeof(buf), "%.2f seconds = %s", secs, SecondsToTime((long long) secs).c_str());

    return buf;
}

////////////////////////////////////////////////////////////////////////////////////////////////////


string CCmdLineArguments::strInputFileName;
bool   CCmdLineArguments::bHelp = false;
int    CCmdLineArguments::iVerboseLevel = 0;
bool   CCmdLineArguments::bShowTiming = false;
bool   CCmdLineArguments::bShowBits = false;
bool   CCmdLineArguments::bCheckSerre = false;
bool   CCmdLineArguments::bUseMonomFile = true;
bool   CCmdLineArguments::bIntegratedRun = false;
string CCmdLineArguments::strAppendInput;
bool   CCmdLineArguments::bMathematicaOutput = false;
string CCmdLineArguments::strMonomialFileName;
bool   CCmdLineArguments::bMaxVertices = false;
int    CCmdLineArguments::iMaxVertices = -1;
bool   CCmdLineArguments::bMaxSRgens = false;
int    CCmdLineArguments::iMaxSRgens = -1;
bool   CCmdLineArguments::bMaxCohoms = false;
int    CCmdLineArguments::iMaxCohoms = -1;
int    CCmdLineArguments::iThreads = 1;

// Reads the value of a limit option. The entire value has to be a decimal number in the range.
static bool ParseLimit(const string &strValue, const char *pOption, int iMin, int iMax, int &iLimit)
{
    // Digits alone make strtol consume the entire value. It returns LONG_MAX on overflow.
    const bool bNumber = !strValue.empty() && (strValue.find_first_not_of("0123456789") == string::npos);
    const long iValue = bNumber ? strtol(strValue.c_str(), NULL, 10) : -1;
    if ((iValue < iMin) || (iValue > iMax))
    {
        ERR_OUT("Invalid value '" << strValue << "' in " << pOption << " option, must be " << iMin << ".." << iMax);
        return false;
    }
    iLimit = (int) iValue;
    return true;
}

void CCmdLineArguments::Clear()
{
    strInputFileName.clear();
    bHelp = false;
    iVerboseLevel = 0;
    bShowTiming = false;
    bCheckSerre = false;
    bUseMonomFile = true;
    bIntegratedRun = false;
    strAppendInput.clear();
    bMathematicaOutput = false;
    strMonomialFileName.clear();
    iThreads = 1;
}

void CCmdLineArguments::PrintHelp()
{
    /* This function shows the help output. */

    CONSOLE_MSG_OUT("Syntax:  cohomcalg [--option1] [--option2] ... InputFileName [> OutputFileName]");
    CONSOLE_MSG_OUT("");
    CONSOLE_MSG_OUT("Command line options:");
    CONSOLE_MSG_OUT("  --in=\"...\"      Treats the text between the quotes like additional");
    CONSOLE_MSG_OUT("                  input data, i.e. like appended content of the input file.");
    CONSOLE_MSG_OUT("  --nomonomfile   Prohibits usage and generation of monomial file.");
    CONSOLE_MSG_OUT("  --checkserre    Computes the Serre dual cohomology for comparison.");
    CONSOLE_MSG_OUT("  --noreduction   Accepted for compatibility. Secondary degrees are now exact.");
    CONSOLE_MSG_OUT("  --hideinput     Does not print the input data read from the input file.");
    CONSOLE_MSG_OUT("  --showtime      Shows timing stats even for application runs < 1 second.");
    CONSOLE_MSG_OUT("  --showbits      Prints the internally used bitmasks for debug output.");
    CONSOLE_MSG_OUT("  --mathematica   Gives formatted output for the Mathematica script version.");
	CONSOLE_MSG_OUT("  --integrated    Produces minimalistic output for application integration.");
    CONSOLE_MSG_OUT("  --verboseN      Provides debug output at level N=1..6, e.g. --verbose3.");
	CONSOLE_MSG_OUT("  --maxX=N        Defines limits for X=verts,srgens,cohoms to N.");
    CONSOLE_MSG_OUT("  --threads=N     Counts for up to N line bundles at the same time, N=1..256.");
    CONSOLE_MSG_OUT("");
    CONSOLE_MSG_OUT("The order of options is irrelevant, but later commands always overwrite");
    CONSOLE_MSG_OUT("prior options, e.g. from '--verbose4 --verbose1' only the later one will");
    CONSOLE_MSG_OUT("have any effect.");
    CONSOLE_MSG_OUT("");
    CONSOLE_MSG_OUT("The input consists of the statements vertex, srideal and ambientcohom and");
    CONSOLE_MSG_OUT("the optional monomialfile. For bundles on complete intersections there are");
    CONSOLE_MSG_OUT("also subvariety, monad, action, cohom and equivariantcohom.");
    CONSOLE_MSG_OUT("");
    CONSOLE_MSG_OUT("The program automatically tries to add the file extension '.in' to the");
    CONSOLE_MSG_OUT("InputFileName. See the package manual for further information.");
}

// A directory can often be opened, but not read. Do not open a pipe here, because that takes its data.
static bool IsReadable(const string &strFileName)
{
    struct stat info;
    if (stat(strFileName.c_str(), &info) == 0 && (info.st_mode & S_IFMT) != S_IFREG) return (info.st_mode & S_IFMT) != S_IFDIR;
    return ifstream(strFileName.c_str()).is_open();
}

bool CCmdLineArguments::ParseCmdLineArguments(int argc, char *argv[])
{
    /* This function parses the C/C++ passed argument lines, which come as an array of strings. Those
       are translated into the static class variables of CCmdLineArguments. */

    Clear();

    if (argc < 2)
    {
        // With no option or anything specified, show the help
        PrintHelp();
        return false;
    }

    // Check if someone actually requested the help
    string strCurArg;
    for (int i=1; i<argc; i++)
    {
        strCurArg = argv[i];
        if ((strCurArg.compare("--help") == 0) ||
            (strCurArg.compare("-help") == 0) ||
            (strCurArg.compare("--?") == 0) ||
            (strCurArg.compare("-?") == 0) ||
            ((i == 1) && ((strCurArg.compare("/help") == 0) || (strCurArg.compare("/?") == 0))))
        {
            bHelp = true;
            PrintHelp();
            return false;
        }
    }

    // An integrated run also has to reply to invalid arguments in front of this option
    for (int i=1; i<argc; i++)
    {
        if (strcmp(argv[i], "--integrated") == 0)
            bIntegratedRun = true;
    }

    // The last argument is expected to be a filename, other than than order is irrelevant
    bool bFileRequired = true;
    for (int i=1; i<argc; i++)
    {
        strCurArg = argv[i];

        if (strCurArg.compare(0, 2, "--") == 0)
        {
			/* The verbose levels refer to the level of console output, with a higher number
			   representing more output. Anything below -5 basically means "shut up", i.e. 
			   virtually all output is turned off. */
			if (strCurArg.compare("--integrated") == 0)  continue; // already handled above
            if (strCurArg.compare("--hideinput") == 0)   { iVerboseLevel = -1; continue; }
            if (strCurArg.compare("--verbose1") == 0)    { iVerboseLevel =  1; continue; }
            if (strCurArg.compare("--verbose2") == 0)    { iVerboseLevel =  2; continue; }
            if (strCurArg.compare("--verbose3") == 0)    { iVerboseLevel =  3; continue; }
            if (strCurArg.compare("--verbose4") == 0)    { iVerboseLevel =  4; continue; }
            if (strCurArg.compare("--verbose5") == 0)    { iVerboseLevel =  5; continue; }
			if (strCurArg.compare("--verbose6") == 0)    { iVerboseLevel =  6; continue; }
            if (strCurArg.compare("--showbits") == 0)    { bShowBits = true; continue; }
            if (strCurArg.compare("--showtime") == 0)    { bShowTiming = true; continue; }
            if (strCurArg.compare("--checkserre") == 0)  { bCheckSerre = true; continue; }
            if (strCurArg.compare("--noreduction") == 0) continue; // retained for older callers
            if (strCurArg.compare("--nomonomfile") == 0) { bUseMonomFile = false; continue; }
            if (strCurArg.compare("--mathematica") == 0) { bMathematicaOutput = true; continue; }
            if (strCurArg.compare(0, 11, "--maxverts=") == 0) {
                if (!ParseLimit(strCurArg.substr(11), "--maxverts", 2, HARD_MAX_VERTICES, iMaxVertices)) return false;
                bMaxVertices = true;
                continue;
            }
            if (strCurArg.compare(0, 12, "--maxsrgens=") == 0) {
                if (!ParseLimit(strCurArg.substr(12), "--maxsrgens", 1, HARD_MAX_SRGENS, iMaxSRgens)) return false;
                bMaxSRgens = true;
                continue;
            }
            if (strCurArg.compare(0, 12, "--maxcohoms=") == 0) {
                if (!ParseLimit(strCurArg.substr(12), "--maxcohoms", 1, HARD_MAX_COHOMS, iMaxCohoms)) return false;
                bMaxCohoms = true;
                continue;
            }
            if (strCurArg.compare(0, 10, "--threads=") == 0) {
                if (!ParseLimit(strCurArg.substr(10), "--threads", 1, HARD_MAX_THREADS, iThreads)) return false;
                continue;
            }
            if (strCurArg.compare(0, 5, "--in=") == 0) { // Read in input to append
                strAppendInput = argv[i];
                strAppendInput.erase(0, 5);
                bFileRequired = false;
                continue;
            }
        }
        else
        {
            // A name with a dash in front is more likely an option with a typing error.
            if ((i < argc-1) && (strCurArg[0] != '-'))
            {
                ERR_OUT("The input file '" << strCurArg << "' has to be the last argument, and only one file is possible.");
                return false;
            }
            else if (i == argc-1)
            {
                // The last argument is supposed to be the input file
                string filename = strCurArg;

                // Test if the input file actually exits
                if (!IsReadable(filename))
                {
                    filename += ".in";
                    if (!IsReadable(filename))
                    {
                        ERR_OUT("Could not open file '" << strCurArg << "' or '" << filename << "'.");
                        return false;
                    }
                }

                // Store the filename and the (default) intermediate monomial file name
                strInputFileName = filename;
                strMonomialFileName = strInputFileName + ".monoms";
                continue;
            }
        }

        ERR_OUT("Command line argument " << i << " ('" << strCurArg << "') could not be recognized.");
        CONSOLE_MSG_OUT("Use option '--help' to show a list of available command line options.");
        return false;
    }

	if (bIntegratedRun)
		iVerboseLevel = -9;

    if (bFileRequired && strInputFileName.empty())
    {
        ERR_OUT("No input file specified.");
        return false;
    }

    return true;
}



////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////



// Elapsed time, as the processor time adds up the time of all threads
typedef chrono::steady_clock Clock;

typedef struct
{
    Clock::time_point t01ApplicationStart;
    Clock::time_point t10SecondarySeqsStart;
    Clock::time_point t30RationalsCountStart;
    Clock::time_point t90ComputationsDone;
    Clock::time_point t99AllDone;
} TimingStats;

static int RunApplication(int argc, char *argv[])
{
    // Start with acquiring some timing information
    TimingStats ts;
    ts.t01ApplicationStart = Clock::now();

    // Output the application information
    stringstream ss;
    ss << endl
       << "    " << APP_NAME << " v" << APP_VERSION << endl
       << "    (compiled for " << APP_PLATFORM << ")" << endl
       << "    " << APP_AUTHOR << endl
       << endl;
    string strAppInfo = ss.str();

    CONSOLE_MSG_OUT(strAppInfo);

    // STEP 1: Analyze the command line arguments
    if (!CCmdLineArguments::ParseCmdLineArguments(argc, argv))
    {
        CONSOLE_MSG_OUT("");
        if (CCmdLineArguments::GetHelp())
            return 0;
		if (CCmdLineArguments::GetIntegratedRun())
			MSG_OUT_NOENDL("{False,\"Invalid command line parameters\"}");
        return 1;
    }

	if (CCmdLineArguments::GetVerboseLevel() >= -5)
		MSG_OUT(strAppInfo);


    // STEP 2: Do all pre-computation initializations
    CBits::InitBitCounter();


    //////////////////////////


    // STEP 3: Read in the input file and print the input data
    CInternalData id;
    if (!id.ReadAndParseInputFile(CCmdLineArguments::GetInputFileName(), CCmdLineArguments::GetAppendInput()))
	{
		if (CCmdLineArguments::GetVerboseLevel() < -5)
			MSG_OUT_NOENDL("{False,\"Invalid input data\"}");
        return 1;
	}

    if (CCmdLineArguments::GetVerboseLevel() >= 0)
    {
        MSG_OUT("Input data:");
        MSG_OUT("===========");
        id.PrintInternalData();
    }

	if (CCmdLineArguments::GetVerboseLevel() >= -5)
	{
		MSG_OUT("");
		MSG_OUT("");
		MSG_OUT("");
	}

    //////////////////////////

    // A wrong ideal would lead to wrong numbers.
    if (!CGeometry::CheckFan(id))
    {
        if (CCmdLineArguments::GetIntegratedRun()) MSG_OUT_NOENDL("{False,\"Invalid input data\"}");
        return 1;
    }

    // STEP 4: Initialize the secondary sequences engine
    CSecondaryCohomology seccohom;

    ts.t10SecondarySeqsStart = Clock::now();

    // Check if we should use a potentially available monomial file for speedup, if so skip steps 5-6
    string strMonomialFileName = CCmdLineArguments::GetMonomialFileName();
    if (strMonomialFileName.empty())
        CCmdLineArguments::SetUseMonomFile(false);

    bool bComputeMonoms = true;
    if (CCmdLineArguments::GetUseMonomFile())
    {
        if (seccohom.GetMonomialsList().ReadMonomialsFile(id, strMonomialFileName))
            bComputeMonoms = false;
        else
        {
            CONSOLE_MSG_OUT("Could not open/read in the monomial file '" << strMonomialFileName << "'.");
            CONSOLE_MSG_OUT("");
        }
    }
    else
    {
        CONSOLE_MSG_OUT("Usage and generation of intermediate monomial files deactivated.");
        CONSOLE_MSG_OUT("");
    }

    if (bComputeMonoms)
    {
        // STEP 5: Start the computation of the secondary sequences
        CONSOLE_MSG_OUT("Starting computation of secondary sequences...");
		if (CCmdLineArguments::GetVerboseLevel() >= 6)
			MSG_OUT("   - Generating secondary sequences...");

        seccohom.BuildUnions(id);

        if (CCmdLineArguments::GetVerboseLevel() >= 4)
        {
            MSG_OUT("Verbose Level 4: Full list of monomials with secondary sequences:");
            MSG_OUT("-----------------------------------------------------------------");
            seccohom.PrintSequences(id, false);
            MSG_OUT("");
            MSG_OUT("");
        }

		if (CCmdLineArguments::GetVerboseLevel() >= 6)
			MSG_OUT("   - Eliminating trivial sequences...");

        if (CCmdLineArguments::GetVerboseLevel() >= 3)
        {
            MSG_OUT("Verbose Level 3: Reduced list of monomials with non-trivial secondary sequences:");
            MSG_OUT("--------------------------------------------------------------------------------");
            seccohom.PrintSequences(id, true);
            MSG_OUT("");
            MSG_OUT("");
        }

        // STEP 6: Compute the secondary/remnant cohomology, i.e. the monomial factors
		if (CCmdLineArguments::GetVerboseLevel() >= 6)
			MSG_OUT("   - Computing cohomology from sequences...");
        if (!seccohom.Compute2ndCohomology(id))
		{
			if (CCmdLineArguments::GetVerboseLevel() < -5)
				MSG_OUT_NOENDL("{False,\"Could not compute secondary cohomology\"}");
            return 1;
		}

        // If we are using intermediate monomial files, it is time for storing the computed data to file
        if (CCmdLineArguments::GetUseMonomFile())
        {
            if (!seccohom.GetMonomialsList().WriteMonomialsFile(id, strMonomialFileName))
            {
                ERR_OUT("Could not write the computed monomials to the file '" << strMonomialFileName << "'. Continuing...");
            }
        }
    }
    else
    {
        CONSOLE_MSG_OUT("Using monomial file '" << strMonomialFileName << "'.");
        CONSOLE_MSG_OUT("");
    }

    // STEP 7: Report the exact contributions.
    if (CCmdLineArguments::GetVerboseLevel() >= 2)
    {
        MSG_OUT("Verbose Level 2: Final list of contributing monomials with factors:");
        MSG_OUT("-------------------------------------------------------------------");
        seccohom.GetMonomialsList().PrintMonomialList(id);
        MSG_OUT("");
        MSG_OUT("");
    }

    CONSOLE_MSG_OUT("Computation of secondary cohomologies and contributions complete.");

    //////////////////////////

    // STEP 8: Count the number of rational functions for alle monomials
    ts.t30RationalsCountStart = Clock::now();

    vector<CCohomology> cohom;
    vector<CKoszul::Result> bundles;
    if (!CRationals::ComputeCohomologies(id, seccohom.GetMonomialsList(), id.GetTargetDivisors(), cohom) ||
        !CKoszul::ComputeAll(id, seccohom.GetMonomialsList(), bundles))
    {
		if (CCmdLineArguments::GetVerboseLevel() < -5)
			MSG_OUT_NOENDL("{False,\"Could not compute the cohomology\"}");
		else
			MSG_OUT("Could not compute the cohomology");
        return 1;
    }

    ts.t90ComputationsDone = Clock::now();


    if (CCmdLineArguments::GetVerboseLevel() >= 1)
    {
        MSG_OUT("Verbose Level 1: Final list of contributing monomials with factors and rationals:");
        MSG_OUT("---------------------------------------------------------------------------------");
        for (unsigned int i=0; i<cohom.size(); i++)
        {
            cohom[i].PrintFullCohomologyMonomialMap(id, seccohom.GetMonomialsList());
            MSG_OUT("");
        }
        MSG_OUT("");
    }

    if (CCmdLineArguments::GetVerboseLevel() >= -5)
	    MSG_OUT("");

    //////////////////////////

    // STEP 9: Provide the final output

    if (CCmdLineArguments::GetMathematicaOutput())
    {
        MSG_OUT("Preformatted output for Mathematica script version of the algorithm implementation:");
        MSG_OUT("-----------------------------------------------------------------------------------");

        string tmp;
        MSG_OUT(id.PrintInternalDataAsMathematicaScriptInput());
        CCohomology::GetMathematicaCohomologiesList(cohom, tmp);
        MSG_OUT(tmp);
        MSG_OUT("");
        MSG_OUT("");
    }

	if (CCmdLineArguments::GetIntegratedRun())
		CCohomology::SummarizeCohomologies(id, cohom, CKoszul::Summarize(bundles));
	else
	{
		if (!cohom.empty()) CCohomology::PrintCohomologies(cohom);
		if (!bundles.empty()) CKoszul::Print(id, bundles);
	}

    ts.t99AllDone = Clock::now();


    // STEP 10: Output timing statistics
    double totaltime = chrono::duration<double>(ts.t99AllDone - ts.t01ApplicationStart).count();
    if (((totaltime > 1.0) || (CCmdLineArguments::GetShowTiming())) && (!CCmdLineArguments::GetIntegratedRun()))
    {
        double secondarycohoms = chrono::duration<double>(ts.t30RationalsCountStart - ts.t10SecondarySeqsStart).count();
        double rationalscount  = chrono::duration<double>(ts.t90ComputationsDone - ts.t30RationalsCountStart).count();
        MSG_OUT("");
        MSG_OUT("");
        MSG_OUT("Application run took " << SecondsToTime(totaltime) << ", more precisely");
        MSG_OUT("    " << SecondsToTime(secondarycohoms) << " for the computation of the secondary cohomology");
        MSG_OUT("    " << SecondsToTime(rationalscount)  << " for the counting of rational functions");
    }

    cout.flush();
    if (!cout)
    {
        ERR_OUT("Could not write the results to the standard output.");
        return 1;
    }

    CONSOLE_MSG_OUT("");
    CONSOLE_MSG_OUT("    All done. Program run successfully completed.");
    CONSOLE_MSG_OUT("");

    return 0;
}


////////////////////////////////////////
    int main(int argc, char *argv[])    //            ###  APPLICATION MAIN ROUTINE  ###
////////////////////////////////////////
{
    /* Well, the main function probably does not require an explanation, but ok: Basically, the
       main routine tells the compiler where the code entry point of the resulting binary is to
       be found and where to start executing the commands. This also defines the lowest level of
       the stack for the running application. So this is, where it all begins.... */

    try
    {
        return RunApplication(argc, argv);
    }
    catch (const exception &e)
    {
        if (dynamic_cast<const bad_alloc *>(&e))
            ERR_OUT("The calculation was stopped, because there is not enough memory.");
        else
            ERR_OUT("The calculation was stopped (" << e.what() << ").");
        if (CCmdLineArguments::GetIntegratedRun())
            MSG_OUT_NOENDL("{False,\"The calculation was stopped\"}");
        return 1;
    }
}

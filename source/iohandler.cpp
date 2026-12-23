////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  iohandler.cpp                                                                                 //
//  =============                                                                                 //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 17.04.2010  File created as iohandler.cpp                                             //
//                      Parses and analyzes the input file format and converts to the internal    //
//                      fast 64-bit integer formal                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <algorithm>
#include <cctype>
#include <iostream>
#include <fstream>
#include <map>
#include <stdexcept>
#include <sstream>

#include "iohandler.h"
#include "tokenizer.h"
#include "main.h"
#include "platform.h"

using namespace std;


////////////////////////////////////////////////////////////////////////////////////////////////////


#define MAX_INPUT_LINES   10000         // Maximal number of lines read from an input file
#define MAX_GLSM_RANGE    (1024*1024)   // GLSM charges may range from -(val) to +(val)
#define MAX_ORDER         10000         // Largest order of a group that acts on the coordinates
#define MAX_COMBINATIONS  100000        // Do not list or save more combinations of independent parts


////////////////////////////////////////////////////////////////////////////////////////////////////

// Besides the class CInternalData defined in the header, there is the class CInputFile which
// entirely handles the interpretation of the input data using the tokenizer, i.e. this class
// basically serves as the "parser" and also handles the first round of checking of the input data.
// Note that this class is entirely restricted to this input file and should never be handles
// externally.

class CInputFile
{
  private:
    // Read data
    map< string, vector<int32_t> > mCoords;         // Coordinates and GLSM charges
    vector< vector<string> >       vSRideal;        // Stanley-Reisner ideal generators
    vector< vector<int32_t> >      vAmbientCohoms;  // Requested ambient cohomologies
    size_t                         numGLSMch;       // Number of GLSM charges (for syntax check)
    vector< vector<int32_t> >      vEquations, vMonadCharges, vMonadConstraints;
    uint64_t                       numMonadTrivial;
    vector<CInternalData::BundleRequest> vBundleRequests;
    vector<CInternalData::Action>  vActions;        // The weights are in the order of the vertices
    vector<string>                 vNames;

  private:
    static bool ReadCharacters(CTokenizer &tok, int64_t order, vector<int32_t> &out);
    bool ParseActionCommand(CTokenizer &tok);
    bool ReadCharges(CTokenizer &tok, vector<int32_t> &out);
    bool ReadListOfCharges(CTokenizer &tok, vector< vector<int32_t> > &out);
    static bool ReadSymbol(CTokenizer &tok, char expected);
    bool ParseSubvarietyCommand(CTokenizer &tok);
    bool ParseMonadCommand(CTokenizer &tok);
    bool ParseCohomCommand(CTokenizer &tok, bool equivariant);

    // The internal parsing functions
    bool ParseVertexCommand(CTokenizer &tok);
    bool ParseSRidealCommand(CTokenizer &tok);
    bool ParseAmbientCohomCommand(CTokenizer &tok);
    bool ParseMonomialFileCommand(CTokenizer &tok);
	bool DiscardCommand(CTokenizer &tok);
    bool ParseInput(const char *pInputData);

    void HandleSyntaxError(size_t iCommandNumber, const char *pCmdStart, ptrdiff_t iErrOffset);

    bool TranslateToInternalData(CInternalData &intdata);

  public:
    CInputFile();
    void Clear();

    // Main data handling functions
    static bool ReadInputFileWithoutComments(string strFileName, string &out_contents);
    bool        ReadAndParseInputFile(string strFileName, string strAppend, CInternalData &out);
};


CInputFile::CInputFile()
{
    Clear();
}

void CInputFile::Clear()
{
    mCoords.clear();
    vSRideal.clear();
    vAmbientCohoms.clear();
    numGLSMch = 0;
    vEquations.clear();
    vMonadCharges.clear();
    vMonadConstraints.clear();
    numMonadTrivial = 0;
    vBundleRequests.clear();
    vActions.clear();
    vNames.clear();
}

// Removes everything between a '%' and the end of the line, which can be CR as well.
static string WithoutComments(const string &text)
{
    string out;
    bool comment = false, quoted = false;
    for (char c : text)
    {
        if (c == '"' && !comment) quoted = !quoted;
        if (c == '%' && !quoted) comment = true;
        if (c == '\n' || c == '\r') comment = quoted = false;
        if (!comment) out += c;
    }
    return out;
}

bool CInputFile::ReadInputFileWithoutComments(string strFileName, string &out_contents)
{
    /* This function simply reads in all lines from the text file and cuts of everything after
       a '%' character, which is reserved for comments. The result is a "comment-free" string
       containing the input file. The file has to have fewer than MAX_INPUT_LINES lines. */

    ifstream ifs(strFileName.c_str());
    string contents;
    size_t nLines = 0;
    for (char buf[4096]; ifs.read(buf, sizeof(buf)) || ifs.gcount(); )
    {
        contents.append(buf, size_t(ifs.gcount()));
        nLines += size_t(count(buf, buf + ifs.gcount(), '\n'));

        // Stop here, as other kinds of files can be very large.
        if (contents.compare(0, 2, "\xff\xfe") == 0 || contents.compare(0, 2, "\xfe\xff") == 0)
        {
            ERR_OUT("The input file '" << strFileName << "' is in the format UTF-16. Save it as plain text or UTF-8.");
            return false;
        }
        if (find(buf, buf + ifs.gcount(), '\0') != buf + ifs.gcount())
        {
            ERR_OUT("The input file '" << strFileName << "' contains zero bytes. It is not a plain text file.");
            return false;
        }
        if (nLines >= MAX_INPUT_LINES)
        {
            ERR_OUT("The input file '" << strFileName << "' has " << MAX_INPUT_LINES << " lines or more. Only fewer lines are supported.");
            return false;
        }
    }
    if (!ifs.is_open() || ifs.bad())
    {
        ERR_OUT("Could not open or read the file '" << strFileName << "'.");
        return false;
    }

    // Some editors write this mark in front of UTF-8.
    if (contents.compare(0, 3, "\xef\xbb\xbf") == 0) contents.erase(0, 3);
    out_contents = WithoutComments(contents);
    return true;
}


bool CInputFile::ReadAndParseInputFile(string strFileName, string strAppend, CInternalData &out)
{
    /* As one may provide input data by file, command line or both, this functions takes care
       of putting those two input sources correctly together. The resulting input is then
       subject to the parsing functions and finally translated into the internal data format
       described in the class CInternalData. */

    string input_data;

    if (!strFileName.empty())
    {
        if (!ReadInputFileWithoutComments(strFileName, input_data))
            return false;
    }

    // The last statement of the file can lack its semicolon.
    input_data.append("\n" + WithoutComments(strAppend));

    if (!ParseInput(input_data.c_str()))
        return false;

    if (!TranslateToInternalData(out))
        return false;

    return true;
}


// Whether a charge is in the supported range
static bool CheckCharge(int64_t value)
{
    if (value <= MAX_GLSM_RANGE && value >= -MAX_GLSM_RANGE) return true;
    ERR_OUT("The charge value " << value << " is out of allowed range " << -MAX_GLSM_RANGE << ".." << MAX_GLSM_RANGE << ".");
    return false;
}

// The first list of charges determines their number.
static bool CheckNumberOfCharges(size_t number, size_t &expected)
{
    if (!number)
    {
        ERR_OUT("The list of GLSM charges is empty.");
        return false;
    }
    if (expected < 1) expected = number;
    if (number == expected) return true;
    ERR_OUT("Unequal number of GLSM charges: " << number << " instead of " << expected << ".");
    return false;
}

void CInputFile::HandleSyntaxError(size_t iCommandNumber, const char *pCmdStart, ptrdiff_t iErrOffset)
{
    /* In case the parsing functions stumble upon some unexpected input, this function handles
       a properly formatted output of the command line indicating where the error was raised. */

    const string input(pCmdStart);
    size_t error = min((size_t) max(iErrOffset, (ptrdiff_t) 0), input.length());

    // If the input ends inside a command, blank lines may follow the last character. Mark the
    // position behind that character instead of an empty line.
    if (error == input.length())
    {
        const size_t end = input.find_last_not_of(" \t\r\n") + 1;
        if (input.find_first_of("\r\n", end) != string::npos)
            error = end;
    }

    // A command can extend over several lines. Show the one with the error and count the
    // offset from its start. A tab takes up one column in the output, just like a space.
    const size_t start = (error > 0) ? input.find_last_of("\r\n", error - 1) + 1 : 0;
    string error_line = input.substr(start, input.find_first_of("\r\n", error) - start);
    replace(error_line.begin(), error_line.end(), '\t', ' ');
    error -= start;

    if (error > 45)
    {
        // If the error comes up at a late character in the line, shorten
        error_line = error_line.substr(0, 16) + "  ...  " + error_line.substr(error - 15, 30);
        error = 16 + 7 + 15;
    }
    else
        error_line = error_line.substr(0, error + 15);

    // Print the error
    ERR_OUT("Syntax error in input file, command no. " << iCommandNumber << ":");
    ERR_OUT_PLAIN(error_line);
    ERR_OUT_PLAIN(string(error, ' ') << '^');
    // Copied text can contain characters that only look like those of the input language.
    if (error < error_line.length() && (unsigned char) error_line[error] >= 0x80)
        ERR_OUT_PLAIN("The marked character is not plain ASCII. Type it again, for example as a space, -, * or \".");
    if (iErrOffset > 0)
        for (const char *command : {"vertex ", "srideal ", "ambientcohom ", "monomialfile ", "subvariety ", "monad ", "action ", "cohom ", "equivariantcohom "})
            if (!input.compare(min((size_t) iErrOffset, input.length()), string(command).length(), command))
                ERR_OUT_PLAIN("Probably the ; before this command is missing.");
}


bool CInputFile::ParseVertexCommand(CTokenizer &tok)
{
    /* This function parses a 'vertex' command, for which the maximal prototype syntax line is

       vertex z  = (  0,  0,  0, -2, -3) | PIC: F | GLSM: (-4,  1,  2,  0,  0,  0,  0,  0);
                 ********************************
       vertex z  = (  0,  0,  0, -2, -3) | GLSM: (-4,  1,  2,  0,  0,  0,  0,  0) | PIC: F;
                 ***********************                                          ********

       where the *-indicated part is optional and may be left out. However, in case it is
       present, it is parsed for syntax as well. */

    string str, strCoordName;
    char c;
    vector<int64_t> dummy, GLSM;
    vector<int32_t> GLSMranged;

    bool bPIC = false;
    bool bGLSM = false;

    if (!tok.GetNextToken().GetWord(str)) return false;
    if (str.compare("vertex") != 0) return false;

    // Read in the vertex name and try to insert
    if (!tok.GetNextToken().GetWord(strCoordName)) return false;
    pair< map< string, vector<int32_t> >::iterator, bool> newcoord = mCoords.insert(pair<string, vector<int32_t> >(strCoordName, GLSMranged));
    if (newcoord.second == false)
    {
        ERR_OUT("Double vertex name '" << strCoordName << "' used.");
        return false;
    }

    if (!tok.GetNextToken().GetSymbol(c)) return false;
    if (c != '=' && c != '|' && c != ';')
    {
        ERR_OUT("The name '" << strCoordName << "' is followed by " << (isprint((unsigned char) c) ? string("'") + c + "'" : "another character")
                << ". The names of coordinates consist of letters and digits.");
        return false;
    }
    if (c == '=')
    {
        // Read and discard the vertex data
        if (!tok.GetIntegerList(dummy)) return false;

        if (!tok.GetNextToken().GetSymbol(c)) return false;
    }
    while (c == '|')
    {
        if (!tok.GetNextToken().GetWord(str)) return false;
        if (str.compare("PIC") == 0)
        {
            if (bPIC)
            {
                ERR_OUT("Double usage of the identifier PIC.");
                return false;
            }
            bPIC = true;

            // Read and discard Picard generator
            if (!tok.GetNextToken().GetSymbol(c)) return false;
            if (c != ':') return false;

            if (!tok.GetNextToken().GetWord(str)) return false;

            if (!tok.GetNextToken().GetSymbol(c)) return false;
        }
        else if (str.compare("GLSM") == 0)
        {
            if (bGLSM) return false; // Only once!
            bGLSM = true;

            // Read in the GLSM charges
            if (!tok.GetNextToken().GetSymbol(c)) return false;
            if (c != ':') return false;

            GLSM.clear();
            if (!tok.GetIntegerList(GLSM)) return false;
            if (!CheckNumberOfCharges(GLSM.size(), numGLSMch)) return false;

            if (!tok.GetNextToken().GetSymbol(c)) return false;
        }
        else
            return false;
    }

    if (c != ';') return false;
    if (!bGLSM)
    {
        ERR_OUT("The coordinate '" << strCoordName << "' has no GLSM charges.");
        return false;
    }

    // We have to check if the GLSM charges are in range and convert to 32-bit vars
    GLSMranged.resize(numGLSMch);
    for (size_t i=0; i<numGLSMch; i++)
    {
        if (!CheckCharge(GLSM[i])) return false;
        GLSMranged[i] = (int32_t) GLSM[i];
    }

    // If we arrive here, then the command line was sane and we can copy the retrieved GLSM data
    vNames.push_back(strCoordName);
    newcoord.first->second.clear();
    newcoord.first->second.assign(GLSMranged.begin(), GLSMranged.end());

    return true;
}


bool CInputFile::ParseSRidealCommand(CTokenizer &tok)
{
    /* This function parses a 'srideal' command, for which the maximal prototype syntax line is

       srideal [u1*u2,  u3*u4];

       where all the product variables have to be present in the list of coordinates/vertices.
       This more or less suggest using the 'srideal' command AFTER the 'vertex' commands. */

    vector<string> vec;
    string str;
    char c;

    if (!tok.GetNextToken().GetWord(str)) return false;
    if (str.compare("srideal") != 0) return false;

    if (!tok.GetNextToken().GetSymbol(c)) return false;
    if (c != '[') return false;

    // Work through the array of Stanley-Reisner generators. The list may be empty or end with a comma.
    for (;;)
    {
        const CToken &first = tok.GetNextToken();
        if (!first.GetWord(str))
        {
            // Anything but a coordinate name has to close the list
            if (!first.GetSymbol(c)) return false;
            if (c != ']') return false;
            break;
        }

        vec.clear();

        // Read in a single SR generator
        for (;;)
        {
            // Each coordinate name is followed by '*', ',' or ']'
            if (!tok.GetNextToken().GetSymbol(c)) return false;

            // Check if the variable is in the list of coordinates
            if (mCoords.find(str) == mCoords.end())
            {
                ERR_OUT("Coordinate/vertex '" << str << "' not specified.");
                return false;
            }
            else
            {
                if (vec.size() >= 63)
                {
                    // In principle, this cannot really happen, as we are only allowing for 63 coordinates
                    // in total, i.e. someone must try something like 'srideal [u*u*u*u*u*...];'
                    ERR_OUT("Only a product of up to 63 coordinates is supported per generator");
                    return false;
                }
                vec.push_back(str);
            }

            if (c == ',') break;    // Ends the current generator
            if (c == ']') break;    // Ends the list of generators
            if (c != '*') return false;

            // Another coordinate following
            if (!tok.GetNextToken().GetWord(str)) return false;
        }

// This check has been removed as it sometimes seems to be sensible to use single generators as well...
/*      if (vec.size() < 2)
		{
			// No sensible toric variety has Stanley-Reisner generators consisting of only a single coordinate
			ERR_OUT("Each Stanley-Reisner ideal generator must be the product of at least 2 coordinates.");
			return false;
		}*/

        vSRideal.push_back(vec);

        if (c == ']') break;    // Otherwise a ',' was read and another generator or the end of the list follows
    }

    if (!tok.GetNextToken().GetSymbol(c)) return false;
    if (c != ';') return false;

    return true;
}


bool CInputFile::ParseAmbientCohomCommand(CTokenizer &tok)
{
    /* This function parses a 'ambientcohom' cmd, for which the maximal prototype syntax line is

       ambientcohom O(3,0,2,-3,-4,-5,0,2);

       where the number of supplied GLSM charges must comply with the number of GLSM charges
       specified in the vertex commands. However, in principle this command may come first, which
       then defines the number of GLSM charges for the vertices. */

    string str;
    vector<int64_t> GLSM;
    char c;

    if (!tok.GetNextToken().GetWord(str)) return false;
    if (str.compare("ambientcohom") != 0) return false;

    if (!tok.GetNextToken().GetWord(str)) return false;
    if (str.compare("O") != 0) return false;

    // Read in the GLSM charges
    if (!tok.GetIntegerList(GLSM)) return false;
    if (!CheckNumberOfCharges(GLSM.size(), numGLSMch)) return false;

    if (!tok.GetNextToken().GetSymbol(c)) return false;
    if (c != ';') return false;

    // Now we have to check the 64-bit GLSM data for range and resort them into
    // a vector of 32-bit variables;
    vector<int32_t> GLSMranged;
    GLSMranged.resize(numGLSMch);
    for (size_t i=0; i<numGLSMch; i++)
    {
        if (!CheckCharge(GLSM[i])) return false;
        GLSMranged[i] = (int32_t) GLSM[i];
    }

    // If we arrive here, everything is sane and we can add the data
    vAmbientCohoms.push_back(GLSMranged);

    return true;
}


bool CInputFile::ReadSymbol(CTokenizer &tok, char expected)
{
    char c;
    return tok.GetNextToken().GetSymbol(c) && c == expected;
}

// Charges of a line bundle, such as (1,0,-2)
bool CInputFile::ReadCharges(CTokenizer &tok, vector<int32_t> &out)
{
    vector<int64_t> list;
    if (!tok.GetIntegerList(list)) return false;
    if (!CheckNumberOfCharges(list.size(), numGLSMch)) return false;
    out.clear();
    for (int64_t value : list)
    {
        if (!CheckCharge(value)) return false;
        out.push_back(int32_t(value));
    }
    return true;
}

// A list such as [(1,4),(1,4)], which may be empty
bool CInputFile::ReadListOfCharges(CTokenizer &tok, vector< vector<int32_t> > &out)
{
    char c;
    if (!ReadSymbol(tok, '[')) return false;
    if (tok.GetCurToken().GetSymbol(c) && c == ']') return ReadSymbol(tok, ']');
    do
    {
        vector<int32_t> charges;
        if (!ReadCharges(tok, charges)) return false;
        out.push_back(charges);
        if (!tok.GetNextToken().GetSymbol(c)) return false;
    }
    while (c == ',');
    return c == ']';
}

bool CInputFile::ParseSubvarietyCommand(CTokenizer &tok)
{
    /* The charges of the equations of a complete intersection:

       subvariety [(1,4),(1,4)];                                                                */

    tok.GetNextToken();
    if (!ReadListOfCharges(tok, vEquations)) return false;
    if (vEquations.empty())
    {
        ERR_OUT("The list of equations is empty. Bundles on the ambient space do not need the command 'subvariety'.");
        return false;
    }
    return ReadSymbol(tok, ';');
}

bool CInputFile::ParseMonadCommand(CTokenizer &tok)
{
    /* The monad O^r -> sum O(N) -> sum O(M) is given by the lists of N and M and the number r:

       monad [(1,0),(0,1),(0,1),(0,1),(0,2)], [(1,5)], 1;                                      */

    int64_t r;
    tok.GetNextToken();
    if (!ReadListOfCharges(tok, vMonadCharges)) return false;
    if (vMonadCharges.empty())
    {
        ERR_OUT("The first list of the monad is empty. Only the second list can be.");
        return false;
    }
    if (!ReadSymbol(tok, ',') || !ReadListOfCharges(tok, vMonadConstraints) || !ReadSymbol(tok, ',')) return false;
    if (!tok.GetNextToken().GetInteger(r)) return false;
    if (r < 0)
    {
        ERR_OUT("The number of trivial line bundles in the monad is negative.");
        return false;
    }
    if (uint64_t(r) + vMonadConstraints.size() >= vMonadCharges.size())
    {
        ERR_OUT("The rank " << vMonadCharges.size() << "-" << vMonadConstraints.size() << "-" << r << " of the monad bundle is not positive.");
        return false;
    }
    numMonadTrivial = uint64_t(r);
    return ReadSymbol(tok, ';');
}

bool CInputFile::ReadCharacters(CTokenizer &tok, int64_t order, vector<int32_t> &out)
{
    vector<int64_t> list;
    if (!tok.GetIntegerList(list)) return false;
    for (int64_t value : list) out.push_back(int32_t((value % order + order) % order));
    return true;
}

bool CInputFile::ParseActionCommand(CTokenizer &tok)
{
    /* The generator of a cyclic group multiplies the coordinates by powers of a root of unity:

       action 5 (0,1,2,3,4), (0);

       The powers are in the order of the vertices. The second list has the powers for the
       equations of the subvariety. Without it the equations are invariant. */

    CInternalData::Action action;
    int64_t order;
    char c;
    tok.GetNextToken();
    if (!tok.GetNextToken().GetInteger(order)) return false;
    if (order < 1 || order > MAX_ORDER)
    {
        ERR_OUT("The order " << order << " of the action is out of the allowed range 1.." << MAX_ORDER << ".");
        return false;
    }
    action.order = int32_t(order);
    if (!ReadCharacters(tok, order, action.weights) || !tok.GetNextToken().GetSymbol(c)) return false;
    if (c == ',' && (!ReadCharacters(tok, order, action.equations) || !tok.GetNextToken().GetSymbol(c))) return false;
    vActions.push_back(action);
    return c == ';';
}

bool CInputFile::ParseCohomCommand(CTokenizer &tok, bool equivariant)
{
    /* The cohomology of a bundle on the subvariety. Except for the Hodge diamond and the
       endomorphisms, the charges of a line bundle for a twist can follow:

       cohom O(2,8);                cohom Tangent;             cohom Cotangent(1,0);
       cohom Lambda2Cotangent;      cohom Lambda2Tangent;      cohom HodgeDiamond;
       cohom Monad;                 cohom DualMonad;           cohom Lambda2DualMonad;
       cohom Lambda2Monad;          cohom EndTangent;          cohom EndMonad simple;
       cohom Tangent generic;

       The word 'simple' states that the bundle only has the obvious endomorphisms. With the word
       'generic', the dimensions that the exact sequences leave open are computed for random
       equations and maps, which gives the result for general ones. The command
       'equivariantcohom' gives the dimensions for each character of the actions. */

    CInternalData::BundleRequest request;
    string word;
    char c;
    tok.GetNextToken();
    if (!tok.GetNextToken().GetWord(request.name)) return false;
    request.power = 1;
    request.simple = false;
    request.generic = false;
    request.equivariant = equivariant;
    request.tangent = true;
    request.type = CInternalData::BUNDLE;

    string rest = request.name;
    const auto starts = [&](const string &prefix)
    {
        if (rest.compare(0, prefix.size(), prefix)) return false;
        rest.erase(0, prefix.size());
        return true;
    };
    bool power = false;
    if (rest == "O") request.type = CInternalData::LINE_BUNDLE;
    else if (rest == "HodgeDiamond") request.type = CInternalData::HODGE_DIAMOND;
    else
    {
        if (starts("End")) request.type = CInternalData::ENDOMORPHISMS;
        else if (starts("Lambda"))
        {
            power = !rest.empty() && isdigit((unsigned char) rest[0]);
            request.power = power ? size_t(rest[0] - '0') : 0;
            rest.erase(0, 1);
            request.type = CInternalData::POWER;
        }
        const bool plain = request.type == CInternalData::BUNDLE;
        if ((plain || power || request.type == CInternalData::ENDOMORPHISMS) && (rest == "Tangent" || rest == "Monad"))
            request.tangent = rest == "Tangent";
        else if ((plain || power) && (rest == "Cotangent" || rest == "DualMonad"))
        {
            request.tangent = rest == "Cotangent";
            request.type = plain ? CInternalData::DUAL_BUNDLE : CInternalData::POWER_OF_DUAL;
        }
        else
        {
            ERR_OUT("Unknown bundle '" << request.name << "'. The names are O, HodgeDiamond, EndTangent, EndMonad, Tangent, Cotangent, "
                    "Monad, DualMonad and powers of the last four such as Lambda2Tangent.");
            return false;
        }
    }

    const bool twist = request.type != CInternalData::HODGE_DIAMOND && request.type != CInternalData::ENDOMORPHISMS;
    if (request.type == CInternalData::LINE_BUNDLE || (twist && tok.GetCurToken().GetSymbol(c) && c == '('))
        if (!ReadCharges(tok, request.charges)) return false;
    while (tok.GetCurToken().GetWord(word))
    {
        bool &option = word == "generic" ? request.generic : request.simple;
        if (option || (word != "generic" && (word != "simple" || request.type != CInternalData::ENDOMORPHISMS))) break;
        option = true;
        tok.GetNextToken();
    }
    if (!ReadSymbol(tok, ';')) return false;
    vBundleRequests.push_back(request);
    return true;
}


bool CInputFile::ParseMonomialFileCommand(CTokenizer &tok)
{
    /* This function parses a 'monomialfile' cmd, for which the two prototype syntax lines are

       monomialfile "filename";
       monomialfile off;

       which allows to change the intermediate monomial filename or turn the monomial file usage
       off alltogether. */

    string str;
    char c;

    if (!tok.GetNextToken().GetWord(str)) return false;
    if (str.compare("monomialfile") != 0) return false;

    const CToken &curtok = tok.GetNextToken();
    if (curtok.GetString(str))
        CCmdLineArguments::SetMonomialFileName(str);
    else if (curtok.GetWord(str))
    {
        if (str.compare("off") == 0)
            CCmdLineArguments::SetUseMonomFile(false);
        else
        {
            ERR_OUT("Could not recognize option '" << str << "'.");
            return false;
        }
    }
    else
        return false;

    if (!tok.GetNextToken().GetSymbol(c)) return false;
    if (c != ';') return false;

    return true;
}


bool CInputFile::DiscardCommand(CTokenizer &tok)
{
    /* This function parses and ignored any command like input, i.e. it looks for a starting WORD
	   token and ignored everything up to the final symbol. Another command before it means that the
	   symbol is missing:

       anycommand (...ignored...);

       This is used for ignored commands for some of our internally developed programs for ease
	   of usage concerning input files. */

    string str;

    // We expect a word as the first token of any command
    if (!tok.GetNextToken().GetWord(str)) return false;

    // Now search for the command end symbol ';'
    while (!tok.GetCurToken().IsEndToken())
    {
        char c;
        const CToken &next = tok.GetNextToken();

        if (next.WhatType() == TOKEN_ERR)
            return false;
        for (const char *command : {"vertex", "picardgen", "srideal", "ambientcohom", "monomialfile", "subvariety", "monad", "action",
                                    "cohom", "equivariantcohom"})
            if (next.GetWord(str) && str == command) return false;
        if (next.GetSymbol(c))
        {
            if (c == ';')
                return true;
        }
    }

    return false;
}


bool CInputFile::ParseInput(const char *pInputData)
{
    /* This functions takes responsibility of reading in the data, i.e. it starts the tokenizer
       and subsequently calls the relevant command parsing functions defined above. It also
       does some basic input checking in addition to the input checking done in the individual
       command parsing functions. In case of parsing errors it calls the HandleSyntaxError
       function to appropriately show the erroneous position. */

    Clear();

    // Run the input through the tokenizer
    CTokenizer tok;
    tok.TokenizeInputString(pInputData);

    string strCommandWord, strReason;
    bool bResult = false;
    CToken token = tok.GetCurToken();

    size_t numCmds = 0;
    size_t nVertexCmds = 0, nSRidealCmds = 0, nAmbientCohomCmds = 0, nMonomialFileCmds = 0;

    // Scan through the keywords
    while (token.GetWord(strCommandWord))
    {
        ptrdiff_t iCmdOffset = token.GetInputOffset();
        const size_t iCmdToken = tok.GetCurTokenIndex();
        numCmds++;

        if (strCommandWord.compare("vertex") == 0)
        {
            // 'vertex' command detected
            nVertexCmds++;
            if (nVertexCmds > 63)
            {
                ERR_OUT("Due to internal limitations only up to 63 vertices are supported.");
                bResult = false;
            }
            else
                bResult = ParseVertexCommand(tok);
        }
        else if (strCommandWord.compare("picardgen") == 0)
        {
			bResult = DiscardCommand(tok);
		}
        else if (strCommandWord.compare("srideal") == 0)
        {
            // 'srideal' command detected
            nSRidealCmds++;
            if (nSRidealCmds > 1)
            {
                ERR_OUT("Multiple 'srideal' commands are forbidden.");
                bResult = false;
            }
            else
                bResult = ParseSRidealCommand(tok);
        }
        else if (strCommandWord.compare("ambientcohom") == 0)
        {
            // 'ambientcohom' command detected
            nAmbientCohomCmds++;
            bResult = ParseAmbientCohomCommand(tok);
        }
        else if (strCommandWord.compare("subvariety") == 0 || strCommandWord.compare("monad") == 0)
        {
            const bool isMonad = strCommandWord.compare("monad") == 0;
            bResult = (isMonad ? vMonadCharges : vEquations).empty();
            if (!bResult)
                ERR_OUT("Multiple '" << strCommandWord << "' commands are forbidden.");
            else
                bResult = isMonad ? ParseMonadCommand(tok) : ParseSubvarietyCommand(tok);
        }
        else if (strCommandWord.compare("cohom") == 0)
            bResult = ParseCohomCommand(tok, false);
        else if (strCommandWord.compare("equivariantcohom") == 0)
            bResult = ParseCohomCommand(tok, true);
        else if (strCommandWord.compare("action") == 0)
            bResult = ParseActionCommand(tok);
        else if (strCommandWord.compare("monomialfile") == 0)
        {
            // 'monomialfile' command detected
            nMonomialFileCmds++;
            if (nMonomialFileCmds > 1)
            {
                ERR_OUT("Multiple 'monomialfile' commands are forbidden.");
                bResult = false;
            }
            else
                bResult = ParseMonomialFileCommand(tok);
        }
        else
        {
            ERR_OUT("Unrecognized command '" << strCommandWord << "' in input file");
            bResult = false;
        }

        // Check if there were some problems in the current run
        if (!bResult)
        {
            // Mark the token that was read last. A command that was rejected before any
            // of its tokens was read is marked at its first word.
            ptrdiff_t iErrOffset = 0;
            if (tok.GetCurTokenIndex() != iCmdToken)
                iErrOffset = tok.GetLastToken().GetInputOffset() - iCmdOffset;
            if (tok.GetLastToken().GetError(strReason))
                ERR_OUT(strReason);
            HandleSyntaxError(numCmds, pInputData + iCmdOffset, iErrOffset);
            return false;
        }

        // The following routine is more of a internal safety check
        token = tok.GetCurToken();
        if (iCmdOffset == token.GetInputOffset())
        {
            // Internal error - we have not advanced one bit  [THIS SHOULD NOT HAPPEN!]
            ERR_OUT("INTERNAL: Not advancing! Terminating at offset " << iCmdOffset << ".");
            return false;
        }
    }

    // A new command always has to start with a WORD, so if we are here we're either at the end of file or wrong input
    if (!token.IsEndToken())
    {
        if (!token.GetError(strReason))
            strReason = "Expecting command.";
        ERR_OUT(strReason);
        HandleSyntaxError(++numCmds, pInputData + token.GetInputOffset(), 0);
        return false;
    }

    if (nVertexCmds < 1)       { ERR_OUT("No coordinates are specified in the input file."); return false; }
    if (nSRidealCmds < 1)      { ERR_OUT("No Stanley-Reisner ideal generators are specified in the input file."); return false; }
    if (nAmbientCohomCmds + vBundleRequests.size() < 1) { ERR_OUT("No request (ambientcohom, cohom or equivariantcohom) is specified in the input file."); return false; }

    if (numGLSMch < mCoords.size() && vEquations.size() > mCoords.size() - numGLSMch)
    {
        ERR_OUT("The subvariety has more equations than the dimension of the ambient space.");
        return false;
    }
    for (const auto &request : vBundleRequests)
    {
        if (request.tangent || !vMonadCharges.empty()) continue;
        ERR_OUT("The bundle '" << request.name << "' needs a 'monad' command.");
        return false;
    }
    for (const auto &request : vBundleRequests)
    {
        // The pairs of maps with the product zero can form several families of different bundles.
        if (!request.generic || request.tangent || !numMonadTrivial || vMonadConstraints.empty()) continue;
        ERR_OUT("The word 'generic' is only available for monads with r = 0 or an empty second list.");
        return false;
    }
    uint64_t numCharacters = 1;
    for (size_t k = 0; k < vActions.size(); ++k)
    {
        auto &action = vActions[k];
        if (action.equations.empty()) action.equations.resize(vEquations.size(), 0);
        const bool wrongWeights = action.weights.size() != mCoords.size();
        if (wrongWeights || action.equations.size() != vEquations.size())
        {
            ERR_OUT("The " << (wrongWeights ? "first" : "second") << " list of action no. " << k + 1 << " has "
                    << (wrongWeights ? action.weights.size() : action.equations.size()) << " numbers, but there are "
                    << (wrongWeights ? mCoords.size() : vEquations.size()) << (wrongWeights ? " coordinates." : " equations."));
            return false;
        }
        numCharacters *= uint64_t(action.order);
        if (numCharacters <= MAX_ORDER && mCoords.size() + vActions.size() <= 64) continue;
        ERR_OUT("At most " << MAX_ORDER << " characters and a total of 64 coordinates and actions are supported.");
        return false;
    }
    for (const auto &request : vBundleRequests)
    {
        if (!request.equivariant || (request.tangent && !vActions.empty())) continue;
        ERR_OUT("The command 'equivariantcohom' needs an 'action' command and is not available for monad bundles.");
        return false;
    }

	if (nVertexCmds > size_t(CCmdLineArguments::GetMaxVertices())) { ERR_OUT("Maximum allowed number of " << CCmdLineArguments::GetMaxVertices() << " coordinates exceeded."); return false; }
	if (vSRideal.size() > size_t(CCmdLineArguments::GetMaxSRgens())) { ERR_OUT("Maximum allowed number of " << CCmdLineArguments::GetMaxSRgens() << " SR generators exceeded."); return false; }
	if (nAmbientCohomCmds + vBundleRequests.size() > size_t(CCmdLineArguments::GetMaxCohoms())) { ERR_OUT("Maximum allowed number of " << CCmdLineArguments::GetMaxCohoms() << " requested cohomologies exceeded."); return false; }

    return true;
}


// Whether no nontrivial combination of the rows of charges is zero. A combination
// that is only zero modulo all three primes would be needed for a wrong answer.
static bool AreRowsIndependent(const map<string, vector<int32_t> > &coordinates, size_t numRows)
{
    for (int64_t p : {2147483647, 2147483629, 2147483587})
    {
        vector<vector<int64_t> > rows(numRows);
        for (size_t i = 0; i < numRows; ++i)
            for (const auto &coordinate : coordinates) rows[i].push_back((coordinate.second[i] % p + p) % p);
        size_t rank = 0;
        for (size_t j = 0; j < coordinates.size() && rank < numRows; ++j)
        {
            size_t pivot = rank;
            while (pivot < numRows && !rows[pivot][j]) ++pivot;
            if (pivot == numRows) continue;
            swap(rows[rank], rows[pivot]);
            for (size_t i = rank + 1; i < numRows; ++i)
            {
                const int64_t factor = rows[i][j], a = rows[rank][j];
                for (size_t k = j; k < rows[i].size(); ++k) rows[i][k] = (rows[i][k] * a % p + (p - factor) * rows[rank][k]) % p;
            }
            ++rank;
        }
        if (rank == numRows) return true;
    }
    return false;
}

bool CInputFile::TranslateToInternalData(CInternalData &intdata)
{
    /* This function translates the data obtained from the file to the internal data formal described
       by the CInternalData class. */

    // First clear out the internal data class
    intdata.Clear();
    intdata.vEquations = vEquations;
    intdata.vMonadCharges = vMonadCharges;
    intdata.vMonadConstraints = vMonadConstraints;
    intdata.numMonadTrivial = numMonadTrivial;
    intdata.vBundleRequests = vBundleRequests;

    // The coordinates are sorted by their names.
    intdata.vActions = vActions;
    for (size_t k = 0; k < vActions.size(); ++k)
        for (size_t i = 0; i < vNames.size(); ++i)
            intdata.vActions[k].weights[distance(mCoords.begin(), mCoords.find(vNames[i]))] = vActions[k].weights[i];

    // Then translate the coordinates
    size_t numCoords = mCoords.size();
    if (numGLSMch >= numCoords)
    {
        ERR_OUT("The number of GLSM charges must be smaller than the number of coordinates.");
        return false;
    }
    if (!AreRowsIndependent(mCoords, numGLSMch))
    {
        ERR_OUT("The GLSM charges are linearly dependent. One of them is a combination of the others for all coordinates.");
        return false;
    }
    map<string, vector<int32_t> >::const_iterator it = mCoords.begin();
    for (size_t i=0; i<numCoords; i++)
    {
        InternalCoordData icd;

        // Copy the name and GLSM charges
        icd.strName.assign(it->first);
        icd.GLSMch.Clear();
        for (size_t j=0; j<numGLSMch; j++)
            icd.GLSMch.x[j] = it->second[j];

        // Assign the 64-bit variable and compute the complete union
        icd.liVar = 0x1ull << i;
        intdata.liCompleteUnion |= icd.liVar;

        // Update the monomial width for output
        intdata.nMaxMonomWidth += icd.strName.length() + 1;

        intdata.vCoords.push_back(icd);
        it++;
    }
    intdata.nMaxMonomWidth--;

    // Now translate the Stanley-Reisner ideal
    size_t numSRgens = vSRideal.size();
    for (size_t i=0; i<numSRgens; i++)
    {
        uint64_t liCurGen = 0;
        size_t numGens = vSRideal[i].size();
        for (size_t j=0; j<numGens; j++)
        {
            // Now, this is ugly linear scanning, but it won't be a real bottleneck for the programm...
            for (size_t k=0; k<numCoords; k++)
            {
                if (intdata.vCoords[k].strName == vSRideal[i][j])
                {
                    liCurGen |= intdata.vCoords[k].liVar;
                    break;
                }
            }
        }
        intdata.vSRgens.push_back(liCurGen);
    }
    intdata.numGLSMch = numGLSMch;

    // Finally translate the target ambient space bundle GLSM charges
    size_t numAmbCohoms = vAmbientCohoms.size();
    for (size_t i=0; i<numAmbCohoms; i++)
    {
        i32vec64 vec;
        vec.Clear();

        for (size_t j=0; j<numGLSMch; j++)
            vec.x[j] = vAmbientCohoms[i][j];

        intdata.vTargetDivisors.push_back(vec);
    }

    return true;
}


////////////////////////////////////////////////////////////////////////////////////////////////////


CInternalData::CInternalData()
{
    Clear();
}

void CInternalData::Clear()
{
    vCoords.clear();
    vSRgens.clear();
    vTargetDivisors.clear();
    vEquations.clear();
    vMonadCharges.clear();
    vMonadConstraints.clear();
    numMonadTrivial = 0;
    vBundleRequests.clear();
    vActions.clear();
    numGLSMch = 0;
    nMaxMonomWidth = 0;
    liCompleteUnion = 0;
}


bool CInternalData::ReadAndParseInputFile(string strFileName, string strAppend)
{
    /* This function simply redirects the Read&Parse task to the CInputFile class while
       providing some elementary output */

	if (CCmdLineArguments::GetVerboseLevel() >= -5)
	{
		if (!strFileName.empty())
		{
			MSG_OUT("Reading in the input file '" << strFileName << "'...");
			MSG_OUT("");
		}
	}

    CInputFile iof;
    if (!iof.ReadAndParseInputFile(strFileName, strAppend, *this))
        return false;

    return true;
}


string CInternalData::Int64ToCoordProduct(uint64_t liProduct, string strSep, string strZeroVal) const
{
    /* This output function takes a 64-bit variable and converts it into human readable form
       using the appropriate coordinate bit masks. */

    string out;

    if (liProduct == 0)
        return strZeroVal;

    // If we have a non-trivial variable, loop throught the coordinates and apply the
    // corresponding bit masks
    size_t numCoords = vCoords.size();
    bool bSep = false;
    for (size_t i=0; i<numCoords; i++)
    {
        if (liProduct & vCoords[i].liVar)
        {
            if (bSep)
                out.append(strSep);
            else
                bSep = true;
            out.append(vCoords[i].strName);
        }
    }

    return out;
}

string CInternalData::Int64ToCoordProductPadded(uint64_t liProduct, string strSep, string strZeroVal) const
{
    /* This output function takes a 64-bit variable and converts it into human readable form
       using the appropriate coordinate bit masks and adds spaces, such that the strings of all
       possible monomials have equal length. */

    string tmp(Int64ToCoordProduct(liProduct, strSep, strZeroVal));
    tmp.resize(nMaxMonomWidth, ' ');
    return tmp;
}

string CInternalData::Int64ToMonomial(uint64_t liProduct) const
{
    /* This output function checks if the output of bits is requested by the command line argument
       and if so adds this output the string obtained from Int64ToCoordProduct */

    if (CCmdLineArguments::GetShowBits())
        return CBits::IntToBinary(liProduct, vCoords.size()) + " = " + Int64ToCoordProduct(liProduct);
    else
        return Int64ToCoordProduct(liProduct);
}

string CInternalData::Int64ToMonomialPadded(uint64_t liProduct) const
{
    /* This output function checks if the output of bits is requested by the command line argument
       and if so adds this output the string obtained from Int64ToCoordProduct. It also applies
       padding to the string to take the variable length into account. */

    if (CCmdLineArguments::GetShowBits())
        return CBits::IntToBinary(liProduct, vCoords.size()) + " = " + Int64ToCoordProductPadded(liProduct);
    else
        return Int64ToCoordProductPadded(liProduct);
}


vector<uint64_t> CInternalData::GetIndependentParts() const
{
    vector<uint64_t> parts;
    for (uint64_t part : vSRgens)
    {
        // The parts found so far are disjoint. Join those that meet the new generator.
        for (size_t i = parts.size(); i-- > 0; )
            if (parts[i] & part)
            {
                part |= parts[i];
                parts.erase(parts.begin() + i);
            }
        parts.push_back(part);
    }
    sort(parts.begin(), parts.end(), [](uint64_t a, uint64_t b) { return (a & (~a + 1)) < (b & (~b + 1)); });
    return parts;
}


void CInternalData::GetCanonicalDivisor(i32vec64 &candiv_out) const
{
    /* This functions computes the canonical divisor, whose charges are the negative of the
       sum of all coordinate charges. */

    candiv_out.Clear();
    size_t numCoords = vCoords.size();
    for (size_t i=0; i<numCoords; i++)
    {
        for (size_t j=0; j<numGLSMch; j++)
            candiv_out.x[j] -= vCoords[i].GLSMch.x[j];
    }
}


vector<int32_t> CInternalData::CombineCharges(const vector<int32_t> &a, const vector<int32_t> &b, int sign) const
{
    vector<int32_t> out(a);
    for (size_t j = 0; j < out.size(); ++j)
    {
        const int64_t sum = int64_t(a[j]) + sign * int64_t(b[j]);
        if (sum > INT32_MAX || sum < -INT32_MAX) throw overflow_error("the charges are too large");
        out[j] = int32_t(sum);
    }
    for (size_t j = numGLSMch; j < out.size(); ++j)
    {
        const int32_t order = vActions[j - numGLSMch].order;
        out[j] = (out[j] % order + order) % order;
    }
    return out;
}


void CInternalData::PrintInternalData()
{
    /* This output functions prints all the data contained in the in CInternalData class in
       formatted form. */

    char buf[1024];

    // First print a list of all coordinates
    size_t numCoords = vCoords.size();
    MSG_OUT("    The described ambient space is of dimension " << GetDimension() << ".");
    MSG_OUT("    There are " << numCoords << " coordinates, each having " << numGLSMch << " GLSM charges:");
    for (size_t i=0; i<numCoords; i++)
    {
        safe_sprintf(buf, sizeof(buf), "        coord %2d:  %3s  |  ", (int) i+1, vCoords[i].strName.c_str());
        string strLine(buf);

        for (size_t j=0; j<numGLSMch; j++)
        {
            safe_sprintf(buf, sizeof(buf), "%3d ", (int) vCoords[i].GLSMch.x[j]);
            strLine.append(buf);
        }

        if (CCmdLineArguments::GetShowBits())
        {
            strLine.append("    |    ");
            strLine.append(CBits::IntToBinary(vCoords[i].liVar, numCoords));
        }

        MSG_OUT(strLine);
    }

    MSG_OUT("");

    // Next comes a list of all the Stanley-Reisner ideal generators
    size_t numSRgens = vSRgens.size();
    MSG_OUT("    There are " << numSRgens << " generators of the Stanley-Reisner ideal:");
    for (size_t i=0; i<numSRgens; i++)
    {
        safe_sprintf(buf, sizeof(buf), "        SRgen %2d:  %s", (int) i+1, Int64ToCoordProductPadded(vSRgens[i]).c_str());
        string strLine(buf);
        if (CCmdLineArguments::GetShowBits())
        {
            strLine.append("    |    ");
            strLine.append(CBits::IntToBinary(vSRgens[i], numCoords));
        }
        MSG_OUT(strLine);
    }

    MSG_OUT("");

    // And finally we print the list of all requested cohomologies
    size_t numAmbCohoms = vTargetDivisors.size();
    if (numAmbCohoms == 1)
        MSG_OUT("    There is " << numAmbCohoms << " ambient space sheaf cohomology requested:");
    else if (numAmbCohoms > 1)
        MSG_OUT("    There are " << numAmbCohoms << " ambient space sheaf cohomologies requested:");
    for (size_t i=0; i<numAmbCohoms; i++)
    {
        safe_sprintf(buf, sizeof(buf), "        cohom %2d:  H^i(A; O(", (int) i+1);
        string strLine(buf);

        for (size_t j=0; j<numGLSMch; j++)
        {
            if (j>0)
                strLine.append(",");
            safe_sprintf(buf, sizeof(buf), "%4d", (int) vTargetDivisors[i].x[j]);
            strLine.append(buf);
        }

        MSG_OUT(strLine << " ))");
    }
    if (vBundleRequests.empty()) return;

    if (numAmbCohoms) MSG_OUT("");
    const auto list = [](const vector<vector<int32_t> > &bundles)
    {
        ostringstream out;
        for (const auto &charges : bundles)
        {
            out << (&charges == &bundles[0] ? "(" : ", (");
            for (size_t j = 0; j < charges.size(); ++j) out << (j ? "," : "") << charges[j];
            out << ")";
        }
        return out.str();
    };
    MSG_OUT("    Equations of the subvariety S:  " << (vEquations.empty() ? "none" : list(vEquations)));
    if (!vMonadCharges.empty())
        MSG_OUT("    Monad:  [" << list(vMonadCharges) << "], [" << list(vMonadConstraints) << "], " << numMonadTrivial);
    for (const auto &action : vActions)
        MSG_OUT("    Action of order " << action.order << ":  " << list({action.weights})
                << (action.equations.empty() ? "" : ", " + list({action.equations})));
    MSG_OUT("    Number of requests on S:  " << vBundleRequests.size());
    for (const auto &request : vBundleRequests)
        MSG_OUT("        " << (request.equivariant ? "equivariantcohom " : "cohom ") << RequestName(request)
                << (request.simple ? " simple" : "") << (request.generic ? " generic" : ""));
}

string CInternalData::RequestName(const BundleRequest &request) const
{
    vector<int32_t> charges = request.charges;      // empty without a twist
    charges.resize(max(charges.size(), numGLSMch));
    const bool isLine = request.type == LINE_BUNDLE;
    ostringstream name;
    name << request.name;
    if (isLine || any_of(charges.begin(), charges.begin() + numGLSMch, [](int32_t charge) { return charge != 0; }))
    {
        name << (isLine ? "(" : " x O(");
        for (size_t j = 0; j < numGLSMch; ++j) name << (j ? "," : "") << charges[j];
        name << ")";
    }
    for (size_t j = numGLSMch; j < charges.size(); ++j) name << (j > numGLSMch ? "," : ", character ") << charges[j];
    return name.str();
}

string CInternalData::PrintInternalDataAsMathematicaScriptInput()
{
    /* This function is used for debug output. It sort of translates the input/internal data stored
       in CInternalData to the form required by the legacy Mathematica 7 script. This allows for
       great convenience when checking the results of the C++ implementation to the results of the
       Mathematica script. */

    // First the coordinates
    string out("    GeometryData = {\n      (*Coordinates*){");

    size_t num_coords = vCoords.size();
    for (size_t i=0; i<num_coords; i++)
    {
        if (i>0)
            out.append(",");
        out.append(vCoords[i].strName);
    }

    // Then the Stanley-Reisner ideal generators as a list of lists
    out.append("},\n      (*Stanley-Reisner*){");

    size_t num_srs = vSRgens.size();
    for (size_t i=0; i<num_srs; i++)
    {
        if (i>0)
            out.append(",");
        out.append("{");
        out.append(Int64ToCoordProduct(vSRgens[i], ","));
        out.append("}");
    }

    // And finally the GLSM charges, which represent the projective equivalence relations
    out.append("},\n      (*Equivalence Relations*){");

    char buf[64];
    for (size_t i=0; i<num_coords; i++)
    {
        if (i>0)
            out.append(",");
        out.append("{");
        for (size_t j=0; j<numGLSMch; j++)
        {
            if (j>0)
                out.append(",");
            safe_sprintf(buf, sizeof(buf), "%d", (int) vCoords[i].GLSMch.x[j]);
            out += buf;
        }
        out.append("}");
    }
    out.append("}\n    };");

    return out;
}


////////////////////////////////////////////////////////////////////////////////////////////////////

// In order to save computational time, there is the possibility to save a monomial list with the
// computed secondary/remnant cohomology to a file and read it back in. This functionality is
// encapsulated in the class CMonomialFile.

class CMonomialFile
{
  private:
    static const std::string Header;
    static const char DELIM;
    static const uint64_t Version;
    static const std::string EndFile;

  public:
    static bool WriteMonomialsFile(const CInternalData &id, std::string strFileName, const CMonomialsList &ml);
    static bool ReadMonomialsFile(const CInternalData &id, std::string strFileName, CMonomialsList &ml);
};

// File format constants
const string   CMonomialFile::Header = "\xA7$ralfsalg/monomial_file/start$\xA7";
const char     CMonomialFile::DELIM = ' ';
const uint64_t CMonomialFile::Version = 10002;              // Increase after format change!
const string   CMonomialFile::EndFile = "\xA7$ralfsalg/monomial_file/end$\xA7";

bool CMonomialFile::WriteMonomialsFile(const CInternalData &id, string strFileName, const CMonomialsList &ml)
{
    /* This private/internal function writes the data from a CMonomialsList class as well as
       some basic information of the current geometry (taken from CInternalData) to a file. */

    // Reading a large file with all combinations can take longer than calculating the parts.
    const uint64_t combinations = ml.GetNumSupports();
    if (combinations > MAX_COMBINATIONS && combinations > ml.nSteps)
    {
        CONSOLE_MSG_OUT("No monomial file is written for the " << combinations << " combinations of independent parts of the Stanley-Reisner ideal.");
        return true;
    }

    // The input can name any file. Only replace an empty file or another monomial file, which
    // may be incomplete or have a different version.
    ifstream existing(strFileName.c_str(), ios_base::in | ios_base::binary);
    string start(Header.length(), 0);
    existing.read(&start[0], start.length());
    start.resize((size_t) existing.gcount());
    existing.close();
    if (Header.compare(0, start.length(), start) != 0)
    {
        ERR_OUT("The existing file '" << strFileName << "' is not a monomial file and is left unchanged.");
        return false;
    }

    // Open the file, if it already exists discard contents
    ofstream ofs(strFileName.c_str(), ios_base::out | ios_base::trunc | ios_base::binary);
    if (!ofs.is_open())
    {
        ERR_OUT("Could not open the monomial file '" << strFileName << "' for writing.");
        return false;
    }

    // The generator masks define the secondary complex. Changing them
    // invalidates all factors even if the dimension stays the same.
    ofs << Header << DELIM << Version << DELIM << id.GetDimension() << DELIM;
    ofs << id.GetNumCoordinates() << DELIM << id.GetNumSRgens() << DELIM;
    for (uint64_t g : id.GetSRgens()) ofs << g << DELIM;
    const CMonomialsList::Supports supports = ml.GetCombinations();
    ofs << supports.size() << DELIM;
    for (const auto &entry : supports)
    {
        ofs << entry.first << DELIM << entry.second.size() << DELIM;
        for (const auto &group : entry.second)
            ofs << group.nGroup << DELIM << group.nFactor << DELIM;
    }
    ofs << EndFile;
    ofs.close();
    return !ofs.fail();
}

bool CMonomialFile::ReadMonomialsFile(const CInternalData &id, string strFileName, CMonomialsList &ml)
{
    ifstream ifs(strFileName.c_str(), ios_base::in | ios_base::binary);
    string tag;
    uint64_t version;
    size_t dim, coords, generators;
    if (!(ifs >> tag >> version) || tag != Header || version != Version) return false;
    if (!(ifs >> dim >> coords >> generators) || dim != id.GetDimension() ||
        coords != id.GetNumCoordinates() || generators != id.GetNumSRgens()) return false;
    for (uint64_t g : id.GetSRgens())
    {
        uint64_t mask;
        if (!(ifs >> mask) || mask != g) return false;
    }

    // Only install the cache once the entire file has been read successfully.
    CMonomialsList::Supports loaded;
    size_t count;
    if (!(ifs >> count) || !count) return false;
    for (size_t i = 0; i < count; ++i)
    {
        uint64_t mask;
        size_t groups;
        if (!(ifs >> mask >> groups) || (mask & ~id.GetCompleteUnion()) ||
            !groups || groups > dim + 1 || loaded.count(mask)) return false;
        CohomGroups &list = loaded[mask];
        for (size_t j = 0; j < groups; ++j)
        {
            uint32_t degree;
            uint64_t factor;
            if (!(ifs >> degree >> factor) || degree > dim || !factor ||
                (j && degree <= list.back().nGroup)) return false;
            list.push_back(CohomContrib{degree, factor});
        }
    }
    if (!(ifs >> tag) || tag != EndFile) return false;

    // The supports inside one part are its own list, combined with the empty support of the
    // others. The remaining entries have to be the combinations of these lists.
    CMonomialsList split;
    for (uint64_t vertices : id.GetIndependentParts())
    {
        CMonomialsList::Supports supports;
        for (const auto &entry : loaded)
            if (!(entry.first & ~vertices)) supports.insert(entry);
        split.AddPart(vertices, supports, 0);
    }
    if (split.GetNumSupports() != count || split.GetHighestDegree() > dim) return false;
    if (split.parts.size() > 1)
    {
        const CMonomialsList::Supports expected = split.GetCombinations();
        for (const auto &entry : loaded)
        {
            const auto it = expected.find(entry.first);
            if (it == expected.end() || it->second.size() != entry.second.size()) return false;
            for (size_t j = 0; j < entry.second.size(); ++j)
                if (it->second[j].nGroup != entry.second[j].nGroup || it->second[j].nFactor != entry.second[j].nFactor)
                    return false;
        }
    }
    ml.parts.swap(split.parts);
    return true;
}


////////////////////////////////////////////////////////////////////////////////////////////////////


void CMonomialsList::AddPart(uint64_t liVertices, Supports &supports, uint64_t steps)
{
    parts.push_back(Part{liVertices, Supports()});
    parts.back().supports.swap(supports);
    nSteps += steps;
}


CohomGroups CMonomialsList::Combine(const CohomGroups &a, const CohomGroups &b)
{
    // At most 63 generators bound the sum of all factors by 2^63.
    map<uint32_t, uint64_t> sum;
    for (const auto &x : a)
        for (const auto &y : b)
            sum[x.nGroup + y.nGroup] += x.nFactor * y.nFactor;
    CohomGroups groups;
    for (const auto &entry : sum) groups.push_back(CohomContrib{entry.first, entry.second});
    return groups;
}


CMonomialsList::Supports CMonomialsList::GetCombinations() const
{
    Supports all;
    all[0] = CohomGroups{CohomContrib{0, 1}};
    for (const auto &part : parts)
    {
        Supports next;
        for (const auto &a : all)
            for (const auto &b : part.supports)
                next[a.first | b.first] = Combine(a.second, b.second);
        all.swap(next);
    }
    return all;
}


uint64_t CMonomialsList::GetNumSupports() const
{
    // The supports are distinct subsets of at most 63 coordinates.
    uint64_t total = 1;
    for (const auto &part : parts) total *= part.supports.size();
    return total;
}


size_t CMonomialsList::GetHighestDegree() const
{
    size_t total = 0;
    for (const auto &part : parts)
    {
        size_t highest = 0;
        for (const auto &entry : part.supports) highest = max(highest, size_t(entry.second.back().nGroup));
        total += highest;
    }
    return total;
}


vector<uint64_t> CMonomialsList::CountByDegree(size_t nDimension) const
{
    // Combine the sets of occupied degrees, stored as bit masks, instead of the supports.
    map<uint64_t, uint64_t> sets;
    sets[1] = 1;
    for (const auto &part : parts)
    {
        map<uint64_t, uint64_t> own, next;
        for (const auto &entry : part.supports)
        {
            uint64_t degrees = 0;
            for (const auto &group : entry.second) degrees |= 1ull << group.nGroup;
            ++own[degrees];
        }
        for (const auto &a : sets)
            for (const auto &b : own)
            {
                uint64_t degrees = 0;
                for (size_t i = 0; i <= nDimension; ++i)
                    if (b.first >> i & 1) degrees |= a.first << i;
                next[degrees] += a.second * b.second;
            }
        sets.swap(next);
    }
    vector<uint64_t> count(nDimension + 1, 0);
    for (const auto &entry : sets)
        for (size_t i = 0; i <= nDimension; ++i)
            if (entry.first >> i & 1) count[i] += entry.second;
    return count;
}


void CMonomialsList::PrintMonomialList(const CInternalData &id) const
{
    if (parts.size() < 2 || GetNumSupports() <= MAX_COMBINATIONS)
    {
        PrintSupports(id, GetCombinations());
        return;
    }
    MSG_OUT("    The " << GetNumSupports() << " contributing monomials are the products of one monomial from each of these lists.");
    for (const auto &part : parts)
        PrintSupports(id, part.supports);
}


void CMonomialsList::PrintSupports(const CInternalData &id, const Supports &supports)
{
    // One denominator can appear in more than one group.
    struct Term
    {
        uint64_t mask, factor;
    };
    vector<vector<Term> > byDegree(id.GetDimension() + 1);
    for (const auto &entry : supports)
        for (const auto &group : entry.second)
            byDegree[group.nGroup].push_back(Term{entry.first, group.nFactor});

    MSG_OUT("    The " << supports.size() << " contributing monomials to the " << id.GetDimension() << "-dimensional variety are:");
    for (size_t degree = 0; degree < byDegree.size(); ++degree)
    {
        MSG_OUT("        H^" << degree << "(X) has " << byDegree[degree].size() << " contributing monomials:");
        for (const auto &term : byDegree[degree])
        {
            const string name = id.Int64ToMonomialPadded(term.mask);
            if (term.factor != 1)
                MSG_OUT("            " << name << "   factor " << term.factor);
            else
                MSG_OUT("            " << name);
        }
    }
}


void CMonomialsList::PrintContributions(const CInternalData &id, const RationalsMap &rationals) const
{
    /* This function lists the monomials with rational functions for one of the requests. The
       numbers in the headings refer to all monomials. */

    const vector<uint64_t> count = CountByDegree(id.GetDimension());
    MSG_OUT("    The " << GetNumSupports() << " contributing monomials to the " << id.GetDimension() << "-dimensional variety are:");
    for (size_t degree = 0; degree < count.size(); ++degree)
    {
        MSG_OUT("        H^" << degree << "(X) has " << count[degree] << " contributing monomials:");
        for (const auto &entry : rationals)
            for (const auto &group : entry.second.groups)
            {
                if (group.nGroup != degree) continue;
                const uint64_t n = entry.second.nRationals, dual = entry.second.nRationalsDual;
                MSG_OUT("            " << id.Int64ToMonomialPadded(entry.first) << " factor " << group.nFactor << " * " << n
                        << " rationals = contribution " << group.nFactor * n
                        << "  |  factor " << group.nFactor << " * " << dual
                        << " dual rationals = contribution " << group.nFactor * dual);
            }
    }
}


bool CMonomialsList::ReadMonomialsFile(const CInternalData &id, std::string strFileName)
{
    /* Wrapper function to access the reading function of the CMonomialFile class. */
    return CMonomialFile::ReadMonomialsFile(id, strFileName, *this);
}

bool CMonomialsList::WriteMonomialsFile(const CInternalData &id, std::string strFileName) const
{
    /* Wrapper function to access the writing function of the CMonomialFile class. */
    return CMonomialFile::WriteMonomialsFile(id, strFileName, *this);
}
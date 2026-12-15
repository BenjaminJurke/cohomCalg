////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  rationals.cpp                                                                                 //
//  =============                                                                                 //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 08.04.2010  File created as rationals.cpp                                             //
//                      Handles the counting of the rational functionsmology which ultimately     //
//                      yields a list of the relevant denominator monomials and their respective  //
//                      multiplicities.                                                           //
//        - 23.02.2010  Added multi-threading support for the computation of secondary sequences. //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <iostream>
#include <sstream>
#include <iomanip>
#include <cstring>
#include <fstream>
#include <string>
#include <stdlib.h>
#include "rationals.h"
#include "main.h"
#include "platform.h"


extern "C" {
#include "polylib/polylib64.h"
}


using namespace std;


////////////////////////////////////////////////////////////////////////////////////////////////////


string CCohomology::GetCohomologyGroupString(const vector<int32_t> &BundleGLSMcharges)
{
    /* This static output function produces the string "H^i(A; O(2,3,2,4))" with the 
       line bundle's divisor charges. */

    char buf[32];
    string strLine = "H^i(A; O(";
    for (size_t j=0; j<BundleGLSMcharges.size(); j++)
    {
        if (j > 0)
            safe_sprintf(buf, sizeof(buf), ",%4d", (int) BundleGLSMcharges[j]);
        else
            safe_sprintf(buf, sizeof(buf), "%4d", (int) BundleGLSMcharges[0]);
        strLine += buf;
    }
    strLine += " ))";
    return strLine;
}

string CCohomology::GetGroupDimensionsString(const vector<uint64_t> &dimensions)
{
    ostringstream out;
    out << "(";
    for (size_t i = 0; i < dimensions.size(); ++i)
    {
        if (i) out << ",";
        out << setw(4) << dimensions[i];
    }
    out << " )";
    return out.str();
}

string CCohomology::GetGroupDimensionsStringNoPadding(const vector<uint64_t> &dimensions)
{
    ostringstream out;
    for (size_t i = 0; i < dimensions.size(); ++i)
    {
        if (i) out << ",";
        out << dimensions[i];
    }
    return out.str();
}

string CCohomology::GetCohomologyString() const
{
    return GetCohomologyGroupString(BundleGLSMch) + " = " + GetGroupDimensionsString(CohomologyDims);
}


void CCohomology::PrintFullCohomologyMonomialMap(const CInternalData &id, bool ShortList) const
{
    /* This wrapper function outputs the full list of contributing monomials, including the
       secondary/remnant cohomology factors and computed numbers rational functions. Basically,
       it completely shows the individual contributions to the cohomology group dimensions. */

    MSG_OUT("Monomials, cohomology factors and rational functions of " << GetCohomologyString());
    monoms.PrintMonomialList(id, true, true, ShortList);
}


void CCohomology::PrintCohomologies(const vector<CCohomology> &cohomologies)
{
    MSG_OUT("Cohomology dimensions:");
    MSG_OUT("======================");
    for (const auto &cohom : cohomologies)
    {
        MSG_OUT("    dim " << cohom.GetCohomologyString());
        MSG_OUT("");
    }
}


void CCohomology::SummarizeCohomologies(const vector<CCohomology> &cohomologies)
{
    // Preserve the integrated format, with one {degree, factor * denominator}
    // entry for each nonzero contribution of each denominator.
    MSG_OUT_NOENDL("{True");
    for (const auto &cohom : cohomologies)
    {
        MSG_OUT_NOENDL(",{{" << GetGroupDimensionsStringNoPadding(cohom.CohomologyDims) << "},{");
        for (size_t i = 0; i < cohom.ContributingDenoms.size(); ++i)
        {
            if (i) MSG_OUT_NOENDL(",");
            MSG_OUT_NOENDL(cohom.ContributingDenoms[i]);
        }
        MSG_OUT_NOENDL("}}");
    }
    MSG_OUT_NOENDL("}");
}


void CCohomology::GetMathematicaCohomologiesList(const vector<CCohomology> &cohomologies, string &out)
{
    /* This function translates the results of the computations, i.e. the dimensions of the
       line bundle sheaf cohomology groups into a form easily comparable to the condensed output
       of the legacy Mathematica 7 script. */

    // First put out the 'LinebundleCohomologyOf' commands, which basically correspond to our
    // 'ambientcohom' commands and specify the line bundle divisor's charges.
    out = "    (*Requested cohomology commands:*)\n";
    char buf[64];
    size_t nCohoms = cohomologies.size();
    for (size_t k=0; k<nCohoms; k++)
    {
        out += "    LinebundleCohomologyOf[{";
        size_t num_glsm = cohomologies[k].BundleGLSMch.size();
        for (size_t i=0; i<num_glsm; i++)
        {
            if (i>0)
                out += ",";
            safe_sprintf(buf, sizeof(buf), "%d", (int) cohomologies[k].BundleGLSMch[i]);
            out += buf;
        }
        out += "}];\n";
    }

    // Next a list of lists containing the computed cohomology dimensions 
    out += "    ResultingCohomologies = {";

    for (size_t k=0; k<nCohoms; k++)
    {
        if (k>0)
            out += ",";
        out += "{";

        out += GetGroupDimensionsStringNoPadding(cohomologies[k].CohomologyDims);
        out += "}";
    }
    out += "}";
}


////////////////////////////////////////////////////////////////////////////////////////////////////


void StringRemoveSpaces(string &stringIn)
{
	size_t pos = 0;
	bool spacesLeft = true;

	while (spacesLeft)
	{
		pos = stringIn.find(" ");
		if(pos != string::npos)
			stringIn.erase(pos, 1);
		else
			spacesLeft = false;
	}
}

void CRationals::PrintPolyLibConstraintMatrix(const CInternalData &id, void *m)
{
    /* This function prints the equalities and inequalities encoded in a PolyLib matrix structure, 
       which is used in the debug output at the highest verbose level. */

    Matrix *Mat = (Matrix *) m;

    char buf[128];
    string tmp, cureqn, mathematica;
    MSG_OUT("    Condition matrix has " << Mat->NbRows << " rows x " << Mat->NbColumns << " columns");
    if ((Mat->NbRows > 0) && (Mat->NbColumns > 0))
    {
        // Run through all rows of the matrix
        for (unsigned int i=0; i<Mat->NbRows; i++)
        {
            safe_sprintf(buf, sizeof(buf), "        line %2d:   ", (int) i+1);
            tmp = buf;

			// Clear the current equation buffer
			cureqn.clear();
			if (i>0)
				mathematica += ",";

			// Check if we have an equality or inequality
			if (Mat->p[i][0] == 0)
            {
                // equality
                tmp += "eq:    ";
                for (unsigned int j=1; j<Mat->NbColumns-1; j++)
                {
                    if (Mat->p[i][j] == 0)
                        safe_sprintf(buf, sizeof(buf), "          ");
                    else
                    {
                        if (Mat->p[i][j] == 1)
                            safe_sprintf(buf, sizeof(buf), "+ %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] == -1)
                            safe_sprintf(buf, sizeof(buf), "- %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] < 0)
                            safe_sprintf(buf, sizeof(buf), "- %3ld*%-3s ", (long int) -Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                        else
                            safe_sprintf(buf, sizeof(buf), "+ %3ld*%-3s ", (long int) Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                    }
                    cureqn += buf;
                }

                safe_sprintf(buf, sizeof(buf), " == %3ld", -(long int) Mat->p[i][Mat->NbColumns-1]);
                cureqn += buf;
            }
            else
            {
                // inquality
                tmp += "ineq:  ";
                for (unsigned int j=1; j<Mat->NbColumns-1; j++)
                {
                    if (Mat->p[i][j] == 0)
                        safe_sprintf(buf, sizeof(buf), "          ");
                    else
                    {
                        if (Mat->p[i][j] == 1)
                            safe_sprintf(buf, sizeof(buf), "+ %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] == -1)
                            safe_sprintf(buf, sizeof(buf), "- %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] < 0)
                            safe_sprintf(buf, sizeof(buf), "- %3ld*%-3s ", (long int) -Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                        else
                            safe_sprintf(buf, sizeof(buf), "+ %3ld*%-3s ", (long int) Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                    }
                    cureqn += buf;
                }

                safe_sprintf(buf, sizeof(buf), " >= %3ld", -(long int) Mat->p[i][Mat->NbColumns-1]);
                cureqn += buf;
            }
			
			tmp += cureqn;

			StringRemoveSpaces(cureqn);
			mathematica += cureqn;

            MSG_OUT(tmp);
        }

		tmp = "Reduce[{";
		tmp += mathematica;
		tmp += "},Integers]";
		MSG_OUT("    Mathematica cmd:  " << tmp << "");
    }
}


struct CountRationalsData {
	const CInternalData &id;
	//const vector<InternalCoordData> &coords;
	const i32vec64 &TargetDivisor;
	uint64_t &out;
	uint64_t monomial;
	//size_t numCoords;
	//size_t numGLSMch;
	bool bReturn;
	size_t worker_id;

	CountRationalsData(const CInternalData &init_InternalData,
		uint64_t init_monomial,
		const i32vec64 &init_TargetDivisor,
		uint64_t &init_out,
		size_t init_numCoords,
		size_t init_numGLSMch,
		size_t init_worker_id) :
			id(init_InternalData),
			TargetDivisor(init_TargetDivisor),
			out(init_out)
	{
		monomial = init_monomial;
		//numCoords = init_numCoords;
		//numGLSMch = init_numGLSMch;
		worker_id = init_worker_id;
		bReturn = false; 
	}
};


void CountRationalFunctionsWorker(void *p_dat)
{
    /* This is the main function for the counting of rational functions. If practically serves
       as the wrapper from our data format to the matrix input format required by the PolyLib. */

	CountRationalsData *crd = (CountRationalsData *) p_dat;
	if (!crd) { ERR_OUT("Internet pointer error in monomial counting worker."); return; }

	const vector<InternalCoordData> &coords = crd->id.GetInternalCoordData();
	size_t numCoords = crd->id.GetNumCoordinates();
	size_t numGLSMch = crd->id.GetNumGLSMch();

    // First we need to create a matrix in the PolyLib format
    Matrix *P = Matrix_Alloc((unsigned int) (numCoords + numGLSMch), (unsigned int) (numCoords + 2));
	if (!P) { crd->bReturn = false; ERR_OUT("Internal allocation error in monomial counting worker."); return; }
    const size_t lastcol = numCoords + 2 - 1;

    i32vec64 constraint_vals;
    constraint_vals.Clear();
    for (size_t j=0; j<numGLSMch; j++)
        constraint_vals.x[j] = crd->TargetDivisor.x[j];

    // Now insert the appropiate values and signs into the matrix elements
    for (size_t i=0; i<numCoords; i++)
    {
        if (crd->monomial & coords[i].liVar)
        {
            // Coordinate is in denominator
            for (size_t j=0; j<numGLSMch; j++)
            {
                value_set_si(P->p[j][i+1], - coords[i].GLSMch.x[j]);
                constraint_vals.x[j] += coords[i].GLSMch.x[j];
            }
        }
        else
        {
            // Coordinate is in nominator
            for (size_t j=0; j<numGLSMch; j++)
                value_set_si(P->p[j][i+1], coords[i].GLSMch.x[j]);
        }
    }

    // The first column of the matrix selects the type of the condition
    for (size_t j=0; j<numGLSMch; j++)
    {
        // Coordinates are equalities, so zero the first column
        value_set_si(P->p[j][0], 0);
        // Put the final target charges in last column
        value_set_si(P->p[j][lastcol], -constraint_vals.x[j]);
    }

    // And finally we require the positivity condition on all variables
    for (size_t i=0; i<numCoords; i++)
    {
        value_set_si(P->p[numGLSMch+i][0], 1);
        value_set_si(P->p[numGLSMch+i][i+1], 1);
    }

    // The "universe matrix" is required by PolyLib (no idea what for....)
    Matrix *C = Matrix_Alloc(1, 2);
    value_set_si(C->p[0][0],1); value_set_si(C->p[0][1],1);

	/*  THIS VERBOSE OUTPUT WAS SHIFTED BEHIND THE COMPUTATION
    if (ccmdlinearguments::getverboselevel() >= 5)
    {
        string tmp = "verbose level 6: rationals counting condition matrix for " + id.int64tomonomial(monomial) + ":";
        msg_out(tmp);

        string tmp2(tmp.length(), '-');
        msg_out(tmp2);

        printpolylibconstraintmatrix(id, p);
    }  
	*/

    // Compute a polynomial approximation of the Ehrhart polynomial and evaluate
    Matrix *Validity_Lattice = 0;
    Enumeration *e = Ehrhart_Quick_Apx(P, C, &Validity_Lattice, 0);
    if (Validity_Lattice) Matrix_Free(Validity_Lattice);

    // Now we need to retrieve the actually interesting data, which is at the moment completely
    // idiotically 'solved'. Why is there no function to simply extract the constant part of an e_value?
    // Furtunately, this does not present a bottleneck to the computational speed, but it's ugly like hell...
	long long int val = 0;
	if (e)
	{
		// Brrr.... temporary files for data retrieval... Oh - and we can't use tmpfile() because
		// Microsoft in their infinite wisdom "broke" the command in Windows Vista / 7, as the default
		// destination is only accessible in Administrator-mode...
		char tmpfilename[64];
		safe_sprintf(tmpfilename, sizeof(tmpfilename), "__x_TMP_polylib_file_%dy.tmp", (int) crd->worker_id);
		//const char *tmpfilename = "__x_TMP_polylib_file_y.tmp";
		FILE *points_val = fopen(tmpfilename, "w+");
		if (!points_val)
		{
			ERR_OUT("Could not open temporary file for computation.");
			crd->bReturn = false; return;
		}

		for (Enumeration *en=e; en; en = en->next)
			print_evalue(points_val, &en->EP, NULL);
		rewind(points_val);

		char buf[16];
		int readres = fscanf(points_val, "%c %lld", buf, &val);
		fclose(points_val);
		remove(tmpfilename);
		if (readres < 2)
		{
			ERR_OUT("INTERNAL: Failed to scan the PolyLib result.");
			crd->bReturn = false; return;
		}
	}
	else
	{
		WARN_OUT("Counting of the rationals erroneous - is your input geometry valid?");

		// During a normal program run, we have the warning output, but in integration mode we treat this as a serious error
		if (CCmdLineArguments::GetVerboseLevel() < -5)
			crd->bReturn = false; return;
	}

    // The variable 'val' now holds our precious number of rational functions
    // A result -1 indicates some serious error in the constraints and therefore in
    // the counting of the rational functions / points in the corresponding polyhedron
    if (val < 0)
    {
        ERR_OUT("INTERNAL: Invalid number of rational functions computed.");
        crd->bReturn = false; return;
    }

    // Debug Output
/*    if (CCmdLineArguments::GetVerboseLevel() >= 5)
    {
		string tmp;
		bool bPrint = true;

		if (val != 0)
			tmp = "verbose level 5: rationals counting condition matrix for " + crd->id.Int64ToMonomial(monomial) + ":";
		else if (CCmdLineArguments::GetVerboseLevel() >= 6)
			tmp = "verbose level 6: rationals counting condition matrix for " + id.Int64ToMonomial(monomial) + ":";
		else
			bPrint = false;

		if (bPrint)
		{
			MSG_OUT(tmp);

			string tmp2(tmp.length(), '-');
			MSG_OUT(tmp2);

			PrintPolyLibConstraintMatrix(id, P);

			MSG_OUT("    Yields value: " << val);
			MSG_OUT("");
		}
    }*/

    // Clean up stuff
    Matrix_Free(C);
    Matrix_Free(P);
    while (e)
    {
        free_evalue_refs(&(e->EP));
        Polyhedron_Free(e->ValidityDomain);
        Enumeration *en = e->next;
        free(e);
        e = en;
    }

    // Store the computed value
	crd->out = (uint64_t) val;

	crd->bReturn = true;
}

std::vector< std::pair<thread *, void *> > CRationals::WorkersList;

//#define USE_MULTITHREADED_MONOMIAL_COUNTING
// It appears that the PolyLib is NOT thread-safe (causing a weird kind of heap corruption), therefore for the moment we are stuck with a single-threaded evaluation of the rational counting... :-(

#ifdef USE_MULTITHREADED_MONOMIAL_COUNTING

bool CRationals::CountRationalFctns(const CInternalData &id, uint64_t monomial, const i32vec64 &TargetDivisor, uint64_t &out)
{
	CountRationalsData *crd = new CountRationalsData(id, monomial, TargetDivisor, out, id.GetInternalCoordData().size(), id.GetNumGLSMch(), WorkersList.size());
	if (!crd)
		return false; 

	tthread::thread *t = new tthread::thread(CountRationalFunctionsWorker, (void*) crd);
	WorkersList.push_back(make_pair(t, crd));

	return true;
}

bool CRationals::WaitForAllWorkersFinish()
{
	while (WorkersList.size() > 0)
	{
		WorkersList[0].first->join();
		if (!(((CountRationalsData *) WorkersList[0].second)->bReturn))
			return false;
		
		delete WorkersList[0].second;  // free the thread data memory
		delete WorkersList[0].first;   // delete the thread
		WorkersList.erase(WorkersList.begin());
	}
	return true;
}

#else

bool CRationals::CountRationalFctns(const CInternalData &id, uint64_t monomial, const i32vec64 &TargetDivisor, uint64_t &out)
{
	CountRationalsData crd = CountRationalsData(id, monomial, TargetDivisor, out, id.GetInternalCoordData().size(), id.GetNumGLSMch(), 0);

	CountRationalFunctionsWorker(&crd);

	return crd.bReturn;
}

bool CRationals::WaitForAllWorkersFinish()
{
	return true;
}

#endif

bool CRationals::ComputeCohomology(const CInternalData &id, CCohomology &result,
                                   const i32vec64 &divisor, bool dual)
{
    // A denominator's lattice-point count is common to all its secondary
    // groups. Keep the two sets of counts separate for --checkserre.
    for (auto &entry : result.monoms.monomials)
    {
        uint64_t &count = dual ? entry.second.nRationalsDual : entry.second.nRationals;
        if (!CountRationalFctns(id, entry.first, divisor, count)) return false;
    }
    if (!WaitForAllWorkersFinish()) return false;

    vector<uint64_t> dimensions(id.GetDimension() + 1, 0);
    for (const auto &entry : result.monoms.monomials)
    {
        const uint64_t count = dual ? entry.second.nRationalsDual : entry.second.nRationals;
        if (!count) continue;
        for (const auto &group : entry.second.groups)
        {
            uint64_t &total = dimensions[group.nGroup];
            if (group.nFactor > (UINT64_MAX - total) / count)
            {
                ERR_OUT("Cohomology dimension exceeds the 64-bit range.");
                return false;
            }
            total += group.nFactor * count;
            if (!dual)
            {
                ostringstream term;
                term << "{" << group.nGroup << "," << group.nFactor << "*"
                     << id.Int64ToCoordProduct(entry.first) << "}";
                result.ContributingDenoms.push_back(term.str());
            }
        }
    }

    if (!dual)
        result.CohomologyDims.swap(dimensions);
    else if (!equal(dimensions.begin(), dimensions.end(), result.CohomologyDims.rbegin()))
    {
        ERR_OUT("Serre duality check failed for " << result.GetCohomologyString()
                << " with dual dimensions " << CCohomology::GetGroupDimensionsString(dimensions));
        return false;
    }
    return true;
}


bool CRationals::ComputeCohomologies(const CInternalData &id, const CMonomialsList &ml, vector<CCohomology> &out_cohomologies)
{
    /* This function makes a batch run through all the requested line bundle divisors specified
       by the input data. The computed data is then stored in an output vector of CCohomology classes. */

    // Clear the output vector
    out_cohomologies.clear();

    size_t numGLSMch = id.GetNumGLSMch();
    size_t numCohoms = id.GetNumTargetDivisors();

    // Run through all the requested line bundle divisors
    for (size_t i=0; i<numCohoms; i++)
    {
        // Show some progress status output
        char buf[128];
        safe_sprintf(buf, sizeof(buf), "Computing target cohomology %d of %d (%.1f%% done)...", (int) (i+1), (int) numCohoms, (double) i*100 / numCohoms);
        CONSOLE_OUT(buf << "       \r");

        // Prepare the input data and compute the cohomology
        const i32vec64 &curtargetdiv = id.GetTargetDivisors()[i];
        
        CCohomology curcohom;
        curcohom.CohomologyDims.clear();
        curcohom.BundleGLSMch.assign(curtargetdiv.x, curtargetdiv.x + numGLSMch);
        curcohom.monoms = ml;
        if (!ComputeCohomology(id, curcohom, curtargetdiv, false))
            return false;

        if (CCmdLineArguments::GetCheckSerre())
        {
            i32vec64 dual;
            id.GetCanonicalDivisor(dual);
            for (size_t j = 0; j < numGLSMch; ++j)
                dual.x[j] -= curtargetdiv.x[j];
            if (!ComputeCohomology(id, curcohom, dual, true))
                return false;
        }
        out_cohomologies.push_back(curcohom);
    }

    CONSOLE_MSG_OUT("Computation of the target cohomology group dimensions complete.");

    return true;
}

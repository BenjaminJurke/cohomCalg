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


#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include "lattice.h"
#include "rationals.h"
#include "main.h"
#include "platform.h"


extern "C" {
#include "polylib/polylib64.h"
}

static_assert(sizeof(Value) == sizeof(int64_t), "PolyLib requires 64-bit arithmetic");
#ifndef VALUE_SUMS_ARE_CHECKED
#error PolyLib has to report overflow in sums
#endif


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


void CCohomology::PrintFullCohomologyMonomialMap(const CInternalData &id, const CMonomialsList &ml) const
{
    /* This wrapper function outputs the full list of contributing monomials, including the
       secondary/remnant cohomology factors and computed numbers rational functions. Basically,
       it completely shows the individual contributions to the cohomology group dimensions. */

    MSG_OUT("Monomials, cohomology factors and rational functions of " << GetCohomologyString());
    ml.PrintContributions(id, Rationals);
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


void CCohomology::SummarizeCohomologies(const CInternalData &id, const vector<CCohomology> &cohomologies, const string &more)
{
    // Preserve the integrated format, with one {degree, factor * denominator}
    // entry for each nonzero contribution of each denominator.
    MSG_OUT_NOENDL("{True");
    for (const auto &cohom : cohomologies)
    {
        MSG_OUT_NOENDL(",{{" << GetGroupDimensionsStringNoPadding(cohom.CohomologyDims) << "},{");
        const char *separator = "";
        for (const auto &entry : cohom.Rationals)
        {
            if (!entry.second.nRationals) continue;  // only for the dual
            for (const auto &group : entry.second.groups)
            {
                MSG_OUT_NOENDL(separator << "{" << group.nGroup << "," << group.nFactor << "*"
                               << id.Int64ToCoordProduct(entry.first) << "}");
                separator = ",";
            }
        }
        MSG_OUT_NOENDL("}}");
    }
    MSG_OUT_NOENDL(more << "}");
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


// PolyLib reports arithmetic overflow with a longjmp to the last CATCH and ends the program if
// there is none. The jump only leaves C functions here. It leaks their memory, which does not
// matter as the calculation stops. Returns false after such an error.
static bool EnumeratePoints(Matrix *P, Matrix *C, Enumeration *&out)
{
    CATCH(any_exception_error)
    {
        return false;
    }
    TRY
    {
        Matrix *validity = nullptr;
        out = Ehrhart_Quick_Apx(P, C, &validity, 0);
        Matrix_Free(validity);
        UNCATCH(any_exception_error);
    }
    return true;
}


// The Hermite form of the charges: charges = (H 0) times a unimodular matrix, with a lower
// triangular matrix H. Returns false after an overflow, as above.
static bool ComputeHermiteForm(Matrix *charges, Matrix *&H)
{
    CATCH(any_exception_error)
    {
        return false;
    }
    TRY
    {
        Matrix *Q = nullptr, *U = nullptr;
        left_hermite(charges, &H, &Q, &U);
        Matrix_Free(Q);
        Matrix_Free(U);
        UNCATCH(any_exception_error);
    }
    return true;
}


// Finds out whether any integers, whatever their signs, have the degree of the divisor. PolyLib gives
// no result otherwise, which looks like an error. Returns false if the numbers are too large.
static bool HasIntegerSolution(const CInternalData &id, const i32vec64 &divisor, bool equivariant, bool &out)
{
    out = true;
    // As in the lattice counter, each action adds an equation with one more unknown.
    const size_t numCoords = id.GetNumCoordinates(), numCharges = id.GetNumGLSMch();
    const size_t numActions = equivariant ? id.GetActions().size() : 0;
    const size_t n = numCoords + numActions, r = numCharges + numActions;
    Matrix *charges = Matrix_Alloc(unsigned(r), unsigned(n)), *H = nullptr;
    if (!charges) return false;
    for (size_t j = 0; j < r; ++j)
        for (size_t i = 0; i < n; ++i) value_set_si(charges->p[j][i], 0);
    for (size_t i = 0; i < numCoords; ++i)
    {
        for (size_t j = 0; j < numCharges; ++j)
            value_set_si(charges->p[j][i], id.GetInternalCoordData()[i].GLSMch.x[j]);
        for (size_t j = 0; j < numActions; ++j)
            value_set_si(charges->p[numCharges+j][i], id.GetActions()[j].weights[i]);
    }
    for (size_t j = 0; j < numActions; ++j)
        value_set_si(charges->p[numCharges+j][numCoords+j], -id.GetActions()[j].order);
    const bool completed = ComputeHermiteForm(charges, H);
    Matrix_Free(charges);
    if (!completed) return false;

    // Each row determines one more unknown.
    vector<int64_t> solution;
    for (size_t j = 0; j < r && out && value_notzero_p(H->p[j][j]); ++j)
    {
        int64_t rest = divisor.x[j];
        double size = 0;
        for (size_t i = 0; i < j; ++i) size += abs(double(H->p[j][i])) * abs(double(solution[i]));
        if (size > 1e18) break;
        for (size_t i = 0; i < j; ++i) rest -= H->p[j][i] * solution[i];
        out = rest % H->p[j][j] == 0;
        solution.push_back(rest / H->p[j][j]);
    }
    Matrix_Free(H);
    return !out || solution.size() == r;
}


// PolyLib keeps its state in global variables.
static mutex polylibAccess;

// This function is missing in its headers. The first argument selects the errors that it prints.
extern "C" void linear_initialize_exception_stack(unsigned int, exception_callback_t, exception_callback_t);

// The only errors that say nothing about other requests
static const char *const dimensionTooLarge = "ERROR: Cohomology dimension exceeds the 64-bit range.";
static const char *const chargesTooLarge = "ERROR: Arithmetic overflow while counting the rationals. The GLSM charges are too large.";

// General fallback where projection would require too many inequalities or
// large values. Dependent charges also end up here and lead to an error.
static bool CountWithPolyLib(const CInternalData &id, uint64_t support,
                             const i32vec64 &divisor, bool equivariant, uint64_t &out, string &error)
{
    lock_guard<mutex> lock(polylibAccess);
    // Overflow has its own error message below. PolyLib would print its functions and source files.
    static bool initialized = false;
    if (!initialized) linear_initialize_exception_stack(0, nullptr, nullptr);
    initialized = true;
    bool solvable;
    const bool decided = HasIntegerSolution(id, divisor, equivariant, solvable);
    if (decided && !solvable)
    {
        out = 0;
        return true;
    }

    const auto &coords = id.GetInternalCoordData();
    const size_t numCoords = coords.size(), numCharges = id.GetNumGLSMch();
    const size_t numActions = equivariant ? id.GetActions().size() : 0;
    const size_t n = numCoords + numActions, r = numCharges + numActions;
    Matrix *P = Matrix_Alloc(unsigned(n + r), unsigned(n + 2));
    if (!P)
    {
        error = "ERROR: Could not allocate PolyLib constraints.";
        return false;
    }

    // Replace each strictly negative exponent by -1-x_i. PolyLib's
    // equalities have the constant term in the final column.
    for (size_t j = 0; j < numActions; ++j)
    {
        // Choose all weights and the character between 0 and m-1, so that the
        // variable t in w.x - m*t = c is never negative.
        const auto &action = id.GetActions()[j];
        const int64_t m = action.order;
        int64_t rhs = divisor.x[numCharges+j];
        Value *row = P->p[numCharges+j];
        value_set_si(row[0], 0);
        for (size_t i = 0; i < numCoords; ++i)
        {
            const bool negative = (support & coords[i].liVar) != 0;
            const int64_t w = action.weights[i];
            value_set_si(row[i+1], negative ? (m - w) % m : w);
            if (negative) rhs += w;
        }
        value_set_si(row[numCoords+j+1], -m);
        value_set_si(row[n+1], -(rhs % m));
    }
    for (size_t j = 0; j < numCharges; ++j)
    {
        int64_t rhs = divisor.x[j];
        value_set_si(P->p[j][0], 0);
        for (size_t i = 0; i < numCoords; ++i)
        {
            const bool negative = (support & coords[i].liVar) != 0;
            const int32_t q = coords[i].GLSMch.x[j];
            value_set_si(P->p[j][i+1], negative ? -q : q);
            if (negative) rhs += q;
        }
        value_set_si(P->p[j][n+1], -rhs);
    }
    for (size_t i = 0; i < n; ++i)
    {
        value_set_si(P->p[r+i][0], 1);
        value_set_si(P->p[r+i][i+1], 1);
    }

    // A two-column context gives PolyLib a problem with no parameters.
    Matrix *C = Matrix_Alloc(1, 2);
    if (!C)
    {
        Matrix_Free(P);
        error = "ERROR: Could not allocate PolyLib context.";
        return false;
    }
    value_set_si(C->p[0][0], 1);
    value_set_si(C->p[0][1], 1);

    Enumeration *e = nullptr;
    const bool completed = EnumeratePoints(P, C, e);
    Matrix_Free(C);
    Matrix_Free(P);
    if (!completed)
    {
        error = chargesTooLarge;
        return false;
    }
    if (!e)
    {
        error = decided ? "ERROR: Counting of the rationals failed - is your input geometry valid?" : chargesTooLarge;
        return false;
    }

    // Enumerate_NoParameters returns one constant polynomial with an integer
    // coefficient. Read its full-width value directly on every platform.
    const enode *node = e->EP.d == 0 ? e->EP.x.p : nullptr;
    if (e->next || !node || node->type != polynomial || node->size != 1 ||
        node->arr[0].d != 1 || node->arr[0].x.n < 0)
    {
        Enumeration_Free(e);
        error = "ERROR: Invalid lattice-point count returned by PolyLib.";
        return false;
    }
    out = static_cast<uint64_t>(node->arr[0].x.n);
    Enumeration_Free(e);
    return true;
}


namespace
{
    // Finds the supports with rational functions among all combinations of supports of the
    // independent parts. When the signs of a few coordinates rule out a solution, all other
    // combinations with these signs are skipped, usually without looking at them.
    class SupportSearch
    {
        // No support with these signs has a solution. The coordinates in negative are part of mask.
        struct Conflict
        {
            uint64_t mask, negative;
        };

        const CInternalData &id;
        const vector<CMonomialsList::Part> &parts;
        const i32vec64 &divisor;
        const bool equivariant;
        LatticeCounter counter;
        vector<Conflict> conflicts;
        vector<const CohomGroups *> chosen;

      public:
        struct Found
        {
            uint64_t support, count;
            CohomGroups groups;
        };
        vector<Found> found;
        uint64_t projected = 0, fallbacks = 0;
        string error;

        SupportSearch(const CInternalData &data, const CMonomialsList &ml, const i32vec64 &d, bool e)
            : id(data), parts(ml.GetParts()), divisor(d), equivariant(e), counter(data, d, e) {}

        bool Run()
        {
            // Coordinates in no generator are never negative.
            uint64_t decided = id.GetCompleteUnion(), reason;
            for (const auto &part : parts) decided &= ~part.liVertices;
            Refute(0, 0, decided, reason);
            return error.empty();
        }

      private:
        // Extends a choice for the parts before the given one, which determines the signs of the
        // decided coordinates. If no extension has a solution because of the signs of some of
        // these coordinates, returns true with the coordinates in reason.
        bool Refute(size_t index, uint64_t support, uint64_t decided, uint64_t &reason)
        {
            for (size_t i = 0; i < conflicts.size(); ++i)
            {
                const Conflict conflict = conflicts[i];
                if ((conflict.mask & ~decided) || (support & conflict.mask) != conflict.negative) continue;
                reason = conflict.mask;
                // Conflicts that apply often move to the front.
                swap(conflicts[i], conflicts[i / 2]);
                return true;
            }
            if (index == parts.size()) return !Count(support, reason);

            const auto &part = parts[index];
            uint64_t combined = 0;
            bool refuted = true;
            for (const auto &entry : part.supports)
            {
                uint64_t why;
                chosen.push_back(&entry.second);
                const bool failed = Refute(index + 1, support | entry.first, decided | part.liVertices, why);
                chosen.pop_back();
                if (!error.empty()) return false;
                if (!failed)
                {
                    refuted = false;
                    continue;
                }
                if (!(why & part.liVertices))
                {
                    // The choice in this part does not matter.
                    reason = why;
                    return true;
                }
                combined |= why & ~part.liVertices;
            }
            if (!refuted) return false;
            reason = combined;
            conflicts.push_back(Conflict{combined, support & combined});
            return true;
        }

        // Returns false if the support is ruled out by the signs in reason.
        bool Count(uint64_t support, uint64_t &reason)
        {
            uint64_t count = 0;
            switch (counter.Count(support, count, reason))
            {
                case LatticeCounter::EMPTY:
                    ++projected;
                    conflicts.push_back(Conflict{reason, support & reason});
                    return false;
                case LatticeCounter::COUNTED:
                    ++projected;
                    break;
                case LatticeCounter::INFINITE:
                    error = "ERROR: Infinitely many rational functions with denominator " + id.Int64ToCoordProduct(support) +
                            " - is your input geometry valid? The ideal does not belong to a complete fan. Probably a generator is wrong or too short.";
                    return true;
                case LatticeCounter::TOO_LARGE:
                    error = dimensionTooLarge;
                    return true;
                case LatticeCounter::STOPPED:
                case LatticeCounter::UNSUPPORTED:
                    ++fallbacks;
                    if (!CountWithPolyLib(id, support, divisor, equivariant, count, error)) return true;
                    break;
            }
            if (count)
            {
                CohomGroups groups{CohomContrib{0, 1}};
                for (const CohomGroups *next : chosen) groups = CMonomialsList::Combine(groups, *next);
                found.push_back(Found{support, count, groups});
            }
            return true;
        }
    };
}


bool CRationals::ComputeCohomology(const CInternalData &id, const CMonomialsList &ml, CCohomology &result,
                                   const i32vec64 &divisor, bool dual, bool equivariant, Messages &messages)
{
    // A denominator's lattice-point count is common to all its secondary
    // groups. Keep the two sets of counts separate for --checkserre.
    SupportSearch search(id, ml, divisor, equivariant);
    if (!search.Run())
    {
        messages.error = search.error;
        return false;
    }
    if (CCmdLineArguments::GetVerboseLevel() >= 2)
    {
        ostringstream line;
        line << "    " << search.projected << " supports counted by projection, " << search.fallbacks << " by PolyLib, "
             << ml.GetNumSupports() - search.projected - search.fallbacks << " skipped\n";
        messages.output += line.str();
    }

    vector<uint64_t> dimensions(id.GetDimension() + 1, 0);
    for (const auto &found : search.found)
    {
        MonomialContributions &entry = result.Rationals[found.support];
        entry.groups = found.groups;
        (dual ? entry.nRationalsDual : entry.nRationals) = found.count;
        for (const auto &group : found.groups)
        {
            uint64_t &total = dimensions[group.nGroup];
            if (group.nFactor > (UINT64_MAX - total) / found.count)
            {
                messages.error = dimensionTooLarge;
                return false;
            }
            total += group.nFactor * found.count;
        }
    }

    if (!dual)
        result.CohomologyDims.swap(dimensions);
    else if (!equal(dimensions.begin(), dimensions.end(), result.CohomologyDims.rbegin()))
    {
        messages.error = "ERROR: Serre duality check failed for " + result.GetCohomologyString() +
                         " with dual dimensions " + CCohomology::GetGroupDimensionsString(dimensions);
        return false;
    }
    return true;
}


bool CRationals::ComputeRequest(const CInternalData &id, const CMonomialsList &ml, CCohomology &result,
                                const i32vec64 &divisor, bool equivariant, Messages &messages)
{
    const size_t numGLSMch = id.GetNumGLSMch();
    result.BundleGLSMch.assign(divisor.x, divisor.x + numGLSMch);
    if (!ComputeCohomology(id, ml, result, divisor, false, equivariant, messages)) return false;
    if (!CCmdLineArguments::GetCheckSerre()) return true;

    i32vec64 dual;
    id.GetCanonicalDivisor(dual);
    for (size_t j = 0; j < numGLSMch; ++j)
    {
        const int64_t charge = int64_t(dual.x[j]) - divisor.x[j];
        if (abs(charge) > INT32_MAX)
        {
            messages.error = chargesTooLarge;
            return false;
        }
        dual.x[j] = int32_t(charge);
    }
    for (size_t j = 0; equivariant && j < id.GetActions().size(); ++j)
    {
        const auto &action = id.GetActions()[j];
        int64_t character = -int64_t(divisor.x[numGLSMch+j]);
        for (int32_t weight : action.weights) character -= weight;
        dual.x[numGLSMch+j] = int32_t((character % action.order + action.order) % action.order);
    }
    return ComputeCohomology(id, ml, result, dual, true, equivariant, messages);
}


bool CRationals::ComputeCohomologies(const CInternalData &id, const CMonomialsList &ml, const vector<i32vec64> &divisors,
                                     vector<CCohomology> &out_cohomologies, bool equivariant, bool markTooLarge)
{
    /* This function makes a batch run through all the requested line bundle divisors specified
       by the input data. The computed data is then stored in an output vector of CCohomology classes.
       The requests are independent of each other. Each thread takes the next one that is left. */

    const size_t numCohoms = divisors.size();
    out_cohomologies.clear();
    out_cohomologies.resize(numCohoms);

    mutex access;                        // protects the following variables and the output
    size_t next = 0, end = numCohoms;    // requests behind an error are not needed anymore
    size_t printed = 0;
    vector<Messages> messages(numCohoms);
    vector<char> done(numCohoms, 0);

    auto work = [&]()
    {
        unique_lock<mutex> lock(access);
        while (next < end)
        {
            // Show some progress status output
            const size_t i = next++;
            char buf[128];
            safe_sprintf(buf, sizeof(buf), "Computing target cohomology %d of %d (%.1f%% done)...", (int) (i+1), (int) numCohoms, (double) i*100 / numCohoms);
            CONSOLE_OUT(buf << "       \r");
            lock.unlock();

            bool success = false;
            try
            {
                success = ComputeRequest(id, ml, out_cohomologies[i], divisors[i], equivariant, messages[i]);
            }
            catch (const exception &)
            {
                // Without memory, not even a message can be stored here.
                messages[i].error.clear();
            }
            if (markTooLarge && (messages[i].error == dimensionTooLarge || messages[i].error == chargesTooLarge))
            {
                const uint64_t mark = messages[i].error == chargesTooLarge ? uint64_t(chargesAreTooLarge) : UINT64_MAX;
                out_cohomologies[i].CohomologyDims.assign(id.GetDimension() + 1, mark);
                success = true;
            }

            // The messages appear in the order of the requests. Those behind an
            // error depend on the timing and are left out.
            lock.lock();
            done[i] = 1;
            if (!success) end = min(end, i);
            for (; printed < numCohoms && printed <= end && done[printed]; ++printed)
                MSG_OUT_NOENDL(messages[printed].output);
        }
    };

    vector<thread> threads;
    const size_t numThreads = min(size_t(CCmdLineArguments::GetThreads()), numCohoms);
    try
    {
        while (threads.size() + 1 < numThreads) threads.emplace_back(work);
    }
    catch (const exception &)
    {
        // Continue with the threads that the system permits.
    }
    work();
    for (auto &t : threads) t.join();
    if (end < numCohoms)
    {
        if (markTooLarge && messages[end].error.empty()) throw bad_alloc();    // fewer requests can still work
        if (messages[end].error.empty())
            ERR_OUT("The calculation was stopped, probably because there is not enough memory.");
        else
            ERR_OUT_PLAIN(messages[end].error);
        return false;
    }

    CONSOLE_MSG_OUT("Computation of the target cohomology group dimensions complete.");

    return true;
}

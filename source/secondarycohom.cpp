////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  secondarycohom.cpp                                                                            //
//  ==================                                                                            //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 04.04.2010  File created as secondarycohom.cpp                                        //
//                      Handles the computations of the secondary cohomology which ultimately     //
//                      yields a list of the relevant denominator monomials and their respective  //
//                      multiplicities.                                                           //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <iterator>
#include <fstream>
#include <ctime>
#include <cstring>
#include <thread>
#include <atomic>

#include "secondarycohom.h"
#include "main.h"
#include "platform.h"


using namespace std;


////////////////////////////////////////////////////////////////////////////////////////////////////


#define TRAVERSE_SMP_THRESHOLD   8192
#define INSERTION_BUFFERSIZE     (1024*1024)      // Size of the insertion buffer window length
#define MONOMIAL_MAP_MAX_FULL_OUTPUT 250      // Max. number of monomials printed with shorten_output


////////////////////////////////////////////////////////////////////////////////////////////////////


void CSecondaryCohomology::Clear()
{
    insertion_prototype.Clear(0);
    unique_monoms.clear();
    min_c_deg = 0;
    max_c_deg = 0;
    len_c_deg = 0;
    monoms.Clear();
}

CSecondaryCohomology::CSecondaryCohomology()
{
    Clear();
}

string CSecondaryCohomology::Print2ndSeq(const MonomData &mondat, int32_t min_out, int32_t max_out)
{
    /* This output function prints the C-degrees of a secondary/remnant sequence in the
       range C^min_out to C^max_out. The output range values are checked for validity.
       Zero C-degrees in this list are replaced by spaces to make tabular output possible. */

    string strTmp;
    char buf[64];

    // Check the C-degree range
    if (min_out < min_c_deg)
        min_out = min_c_deg;
    if (max_out > max_c_deg)
        max_out = max_c_deg;

    // Loop through the range and print any non-zero C-degree, otherwise spaces
    for (int32_t j=min_out; j<=max_out; j++)
    {
        safe_sprintf(buf, sizeof(buf), "C^%d=%lld  ", (int) j, (long long int) mondat.c[j-min_c_deg]);
        if (mondat.c[j-min_c_deg] != 0)
            strTmp += buf;
        else
            strTmp += string(strlen(buf), ' ');
    }
    return strTmp;
}

string CSecondaryCohomology::Print2ndSeq(const MonomData &mondat)
{
    /* This output functions prints the C-degrees of the secondary/remnant sequence starting
       with the first and ending with the last non-zero C-degree. Note that this is
       NOT suitable for tabular output. */

    size_t seq_start, seq_end;
    if (GetIntSequenceStartEnd(mondat.c, seq_start, seq_end))
        return Print2ndSeq(mondat, (int32_t) seq_start+min_c_deg, (int32_t) seq_end+min_c_deg);
    else
        return "zero sequence";
}

string CSecondaryCohomology::PrintMonomialWith2ndSeq(const CInternalData &id, MonomMap::const_iterator monom, int32_t min_out, int32_t max_out)
{
    /* This output function prints the monomial (and potentially the internal bit-mask), determines
       the length of the non-zero part of the C-degrees and prints the range of C-degrees from
       min_out to max_out. */

    char buf[64];
    size_t seq_start = 0, seq_end = 0;
    safe_sprintf(buf, sizeof(buf), " with %4ld total (len %2d):   ", (long int) monom->second.num, (int) (seq_end - seq_start + 1));

    // Check if we have a zero sequence
    if (GetIntSequenceStartEnd(monom->second.c, seq_start, seq_end))
        return id.Int64ToMonomialPadded(monom->first) + buf + Print2ndSeq(monom->second, min_out, max_out);
    else
        return id.Int64ToMonomialPadded(monom->first) + buf + "zero sequence";
}


void CSecondaryCohomology::PrintMonomMap(const CInternalData &id, bool shorten_output)
{
    /* This output function prints the entire monomial map in tabular form. Only the necessary
       part of the secondary/remnant sequences is printed. Furthermore an automatic shortening
       of excessive large outputs can be activated. */

    // Determine the smallest and highest non-trivial c-degree in the entire list
    int32_t min_deg = len_c_deg;
    int32_t max_deg = 0;
    for (MonomMap::const_iterator set_iter = unique_monoms.begin(); set_iter != unique_monoms.end(); set_iter++)
    {
        int32_t i;

        // Check FORWARDS from the beginning
        for (i = 0; i<min_deg; i++)
        {
            if (set_iter->second.c[i] != 0)
            {
                min_deg = i;
                break;
            }
        }

        // Check BACKWARDS from the end
        for (i = len_c_deg-1; i >= max_deg; i--)
        {
            if (set_iter->second.c[i] != 0)
            {
                max_deg = i+1;
                break;
            }
        }
    }
    min_deg += min_c_deg;
    max_deg += min_c_deg;

    // Now print the monomials
    size_t numelems = unique_monoms.size();
    MonomMap::const_iterator set_iter = unique_monoms.begin();
    MSG_OUT("There are " << numelems << " elements in the monomial map (using " << (len_c_deg * sizeof(int64_t) * numelems + sizeof(int64_t) + sizeof(uint64_t)) << " bytes of memory):");
    for (size_t i=0; i<numelems; i++)
    {
        MSG_OUT("    " << PrintMonomialWith2ndSeq(id, set_iter, min_deg, max_deg));
        set_iter++;

        // Check if the output should be shortened
        if (shorten_output)
        {
            if (numelems > MONOMIAL_MAP_MAX_FULL_OUTPUT)
            {
                if ((i >= 50) && (i < numelems - 50))
                {
                    MSG_OUT("(.....)");
                    i = numelems - 50;
                }
            }
        }
    }
}


/////////////////////////
// The big main functions


bool CSecondaryCohomology::Init2ndSequences(const CInternalData &id)
{
    /* This function initializes the CSecondaryStructure and computes the theoretical
       minimal and maximal C-degree level. It also prepares the corresponding insertion
       prototype for speedup. */

    // Clear the list of unique monomials resulting from unions;
    unique_monoms.clear();

    // Determine the min/max values of the secondary complex
    min_c_deg = 1 - (int32_t) id.GetNumSRgens();
    max_c_deg = (int32_t) id.GetNumCoordinates();
    len_c_deg = max_c_deg - min_c_deg + 1;

    // Prepare the insertion prototype dummy for speedup
    insertion_prototype.Clear(len_c_deg);

    return true;
}


struct FastMonomialData
{
    uint64_t monomial;
    int nka;

  public:
    friend inline bool operator<(const FastMonomialData &lhs, const FastMonomialData &rhs) { return lhs.monomial < rhs.monomial; };
};

void SortAndFlushBuffer(vector<FastMonomialData> &buffer, MonomMap &unique_monoms, size_t max_run, MonomData &insertion_prototype, int min_c_deg)
{
    /* This internal helper function flushes the monomial insertion buffer. As the monomials
       are kept in an associate list, it helps to presort the monomials, such that the number
       of look-ups in the associative index is minimized. */

    if (max_run > 0)
    {
        // Sort the insertion buffer
        sort(buffer.begin(), buffer.begin()+max_run);

        // The first one we have to get by hand
        pair<MonomMap::iterator, bool> ret = unique_monoms.insert(pair<uint64_t, MonomData>(buffer[0].monomial, insertion_prototype));
        ret.first->second.num++;
        ret.first->second.c[buffer[0].nka - min_c_deg]++;

        // Now loop through the buffer
        for (size_t i=1; i<max_run; i++)
        {
            // Check if the monomial is still the same, otherwise get a new one
            if (ret.first->first != buffer[i].monomial)
                ret = unique_monoms.insert(pair<uint64_t, MonomData>(buffer[i].monomial, insertion_prototype));

            // Increase data
            ret.first->second.num++;
            ret.first->second.c[buffer[i].nka - min_c_deg]++;
        }
    }
}


struct TraverseWorkerData
{
	unsigned int worker_id;
	MonomMap unique_monoms;
	vector<FastMonomialData> vBuffer;
	uint64_t window_start, window_end, window_width, buffer_runs;
	MonomData *insertion_prototype;
	int32_t min_c_deg;
	vector<uint64_t> SRunion[4];
	vector<atomic<double> > *Status;
};

void TraverseWorkerFunction(void *p_dat)
{
	TraverseWorkerData *wd = (TraverseWorkerData *) p_dat;
	FastMonomialData *pbuf;

	// This is the expensive main loop
    for (uint64_t buffer_loop = 0; buffer_loop < wd->buffer_runs; buffer_loop++)
    {
		uint64_t window_start = wd->window_start + buffer_loop * INSERTION_BUFFERSIZE;
        uint64_t window_end = window_start + INSERTION_BUFFERSIZE - 1;
		if (window_end > wd->window_end)
			window_end = wd->window_end;

        pbuf = &wd->vBuffer[0];

        for (uint64_t sr_combi=window_start; sr_combi<=window_end; sr_combi++, pbuf++)
        {
            uint64_t genunion = wd->SRunion[0][sr_combi & 0xffffu] | wd->SRunion[1][(sr_combi >> 16) & 0xffffu] | wd->SRunion[2][(sr_combi >> 32) & 0xffffu] | wd->SRunion[3][(sr_combi >> 48) & 0xffffu];
            pbuf->monomial = genunion;
            pbuf->nka = CBits::CountBits(genunion) - CBits::CountBits(sr_combi);
        }

		SortAndFlushBuffer(wd->vBuffer, wd->unique_monoms, (size_t) (window_end-window_start + 1), *wd->insertion_prototype, wd->min_c_deg);

        // Show some progress status output
		(*wd->Status)[wd->worker_id] = (double) (window_end - wd->window_start) / wd->window_width;
    }
}

struct StatusWorkerData {
	vector<atomic<double> > *status;
	clock_t start;
	atomic<bool> Run;
};

void StatusOutputWorker(void *p_dat)
{
	StatusWorkerData *wstat = (StatusWorkerData *) p_dat;
	if (!wstat)
		return;

	while (wstat->Run)
	{
		double dTotal = 0.0;
		for (size_t i=0; i<wstat->status->size(); i++)
			dTotal += (*wstat->status)[i];
		dTotal /= wstat->status->size();
		double dSecElapsed = (double) (clock() - wstat->start) / CLOCKS_PER_SEC;
		double dSecRemaining = (dTotal > 0.0) ? ((1.0 - dTotal) / dTotal) * dSecElapsed : 1.0;
		dTotal *= 100;
		
		char buf[64];
		safe_sprintf(buf, sizeof(buf), "%.2f", dTotal);
		CONSOLE_OUT("  " << buf << "% completed (" << SecondsToTime((clock_t) dSecRemaining) << " remaining)...");

		CONSOLE_OUT("            \r");

		SleepMilliSec(100);
	}
}


bool CSecondaryCohomology::TraverseSRpowerset(const CInternalData &id)
{
    /* This is the main powerset traverse function, which loops through the entire range
       of subsets of the Stanley-Reisner generators and computes the corresponding
       monomial unions as well as the secondary/remnant sequences. */

    // As an enormous speedup, we are using a union buffer analogous to the counting of the bits
    // Since we are dealing with 64 bit variables, we are using 4 bit buffer for 16-bit blocks, such
    // that the buffer size is 4*8*64 KB = 2 MBr. Note that this buffer has to be allocated
    // dynamically, otherwise the MS VS compiler throws a stack overflow in debug mode.


	// Prepare and setup the worker threads
	unsigned int numWorkers = thread::hardware_concurrency();
	if (numWorkers == 0)
		numWorkers = 4;

    // Compute the maximal SR bitmask value and the number of buffer runs
    size_t number_of_srgens = id.GetNumSRgens();
    uint64_t sr_powerset_max = (0x1ull << number_of_srgens);
	if (sr_powerset_max < TRAVERSE_SMP_THRESHOLD)
		numWorkers = 1;
	uint64_t sr_powerset_max_per_worker = sr_powerset_max / numWorkers;

    // Allocate the insertion buffer (typically around 12-16 MB)
	vector<TraverseWorkerData> workerdat(numWorkers);
	vector<uint64_t> paddedSRvec(id.GetSRgens());
	paddedSRvec.resize(64, 0);
	vector<atomic<double> > WorkerStatus(numWorkers);
	for (auto &status : WorkerStatus) status = 0.0;
	for (unsigned int k = 0; k < numWorkers; k++)
	{
		workerdat[k].vBuffer.resize(INSERTION_BUFFERSIZE);
		workerdat[k].window_start = k*sr_powerset_max_per_worker;
		workerdat[k].worker_id = k;
		workerdat[k].window_end = (k+1)*sr_powerset_max_per_worker - 1;
		if (k==numWorkers-1)
			workerdat[k].window_end = sr_powerset_max - 1;
		workerdat[k].window_width = workerdat[k].window_end - workerdat[k].window_start + 1;
		workerdat[k].buffer_runs = workerdat[k].window_width / INSERTION_BUFFERSIZE;
		if (workerdat[k].window_width % INSERTION_BUFFERSIZE != 0)
			workerdat[k].buffer_runs++;
		workerdat[k].insertion_prototype = &insertion_prototype;
		workerdat[k].min_c_deg = min_c_deg;
		workerdat[k].Status = &WorkerStatus;

		// Init the worker buffer
		for (size_t i=0; i<4; i++)
		{
			workerdat[k].SRunion[i].resize(0x1u << 16);
			for (size_t j=0; j<(0x1u << 16); j++)
			{
				uint64_t combi = uint64_t(j) << (i*16);
				uint64_t genunion = 0;
				for (size_t k=0; k<16; k++)
				{
					if (combi & (0x1ull << (k + i*16)))
						genunion |= paddedSRvec[k + i*16];
				}
				workerdat[k].SRunion[i][j] = genunion;
			}
		}
		
	}
	paddedSRvec.clear();

    // Keep progress reporting within the lifetime of the worker data.
    vector<thread> workers;
    for (size_t k = 0; k < numWorkers; ++k)
        workers.emplace_back(TraverseWorkerFunction, &workerdat[k]);

    StatusWorkerData progress;
    progress.Run = true;
    progress.status = &WorkerStatus;
    progress.start = clock();
    thread reporter;
    if (sr_powerset_max >= TRAVERSE_SMP_THRESHOLD)
        reporter = thread(StatusOutputWorker, &progress);

    for (auto &worker : workers) worker.join();
    progress.Run = false;
    if (reporter.joinable()) reporter.join();

	// Piece together the individually generated data
	unique_monoms.clear();
	for (size_t k = 0; k<numWorkers; k++)
	{
		MonomMap::iterator it = workerdat[k].unique_monoms.begin();

		while (it != workerdat[k].unique_monoms.end())
		{
			pair<MonomMap::iterator, bool> ret = unique_monoms.insert(pair<uint64_t, MonomData>(it->first, it->second));
			if (ret.second==false)
			{
				size_t chain_len = it->second.c.size();
				ret.first->second.num += it->second.num;
				for (size_t r = 0; r < chain_len; r++)
					ret.first->second.c[r] += it->second.c[r];
			}
			it++;
		}
	}

    CONSOLE_OUT(string(75, ' ') << "\r");

    return true;
}


bool CSecondaryCohomology::Compute2ndCohomFromTrivialSequences(const CInternalData &id)
{
    // Only a sequence concentrated in one degree determines its homology
    // without computing any differentials. This includes the empty denominator.
    for (MonomMap::iterator it = unique_monoms.begin(); it != unique_monoms.end(); )
    {
        size_t first, last;
        if (!GetIntSequenceStartEnd(it->second.c, first, last))
            return false;
        if (first != last)
        {
            ++it;
            continue;
        }
        int degree = int(first) + min_c_deg;
        if (degree < 0 || size_t(degree) > id.GetDimension())
        {
            ERR_OUT("Invalid secondary degree for " << id.Int64ToMonomial(it->first));
            return false;
        }
        monoms.AddContribution(it->first, degree, it->second.c[first]);
        unique_monoms.erase(it++);
    }
    return true;
}


namespace
{
    // In the secondary complex for Q, a k-generator cover of Q has degree
    // |Q|-k. Its differential deletes one generator, with alternating signs,
    // keeping exactly those faces that still cover Q (arXiv:1006.2392, sec. 3).
    typedef vector<uint64_t> Basis;

    // The full power-set traversal above gives chain dimensions, but loses
    // the incidence information. Reconstruct the basis only for nontrivial
    // sequences. Materialising every cover can require hundreds of millions
    // of columns. Cancel contractible pairs using the Lyubeznik subcomplex
    // of the Taylor resolution (arXiv:1612.02737, section 2). It has the same
    // multigraded homology, with the same signed deletion on retained faces.
    //
    // Build in decreasing generator order. For every suffix, its least index
    // must be the first generator dividing the union of that suffix.
    void BuildBasis(const vector<uint64_t> &gens, uint64_t target, size_t limit,
                    uint64_t covered, uint64_t chosen, vector<Basis> &basis)
    {
        if (covered == target)
        {
            basis[CBits::CountBits(chosen)].push_back(chosen);
            return;
        }

        uint64_t available = covered;
        for (size_t i = 0; i < limit; ++i)
        {
            available |= gens[i];
            if (available != target) continue;  // no completion with indices <= i
            const uint64_t next = covered | gens[i];
            size_t j = 0;
            while (j < i && (gens[j] & next) != gens[j]) ++j;
            if (j == i)
                BuildBasis(gens, target, i, next, chosen | (1ULL << i), basis);
        }
    }

    // Sparse column elimination. Products of two residues fit in uint64_t.
    // Avoid division by cross-multiplying with the pivot coefficient.
    size_t RankModulo(const Basis &columns, const set<uint64_t> &rows, uint32_t prime)
    {
        typedef map<uint64_t, uint32_t> Column;
        map<uint64_t, Column> pivots;
        for (uint64_t generators : columns)
        {
            Column col;
            uint32_t sign = 1;
            for (uint64_t bits = generators; bits; bits &= bits - 1)
            {
                const uint64_t face = generators ^ (bits & -bits);
                if (rows.count(face)) col[face] = sign;
                sign = prime - sign;  // deleted position counts even for omitted faces
            }

            while (!col.empty())
            {
                Column &pivot = pivots[col.begin()->first];
                if (pivot.empty())
                {
                    pivot.swap(col);
                    break;
                }
                const uint64_t a = pivot.begin()->second;
                const uint64_t b = col.begin()->second;
                for (auto &entry : col)
                    entry.second = uint32_t(a * entry.second % prime);
                for (const auto &entry : pivot)
                {
                    uint32_t &value = col[entry.first];
                    value = uint32_t((value + prime - b * entry.second % prime) % prime);
                    if (!value) col.erase(entry.first);
                }
            }
        }
        return pivots.size();
    }

    bool IsPrime(uint32_t odd)
    {
        for (uint32_t i = 3; i * i <= odd; i += 2)
            if (odd % i == 0) return false;
        return true;
    }

    // Rank over Q (and hence C), certified even in the presence of torsion.
    // For r the largest modular rank, every (r+1)-minor is divisible by
    // every prime tested. Each column has at most 64 entries +/-1, so
    // Hadamard bounds these minors by 8^(r+1). Once the product of primes
    // exceeds this bound all such minors vanish over the integers. Each
    // prime exceeds 2^30, so we need floor(r/10) + 1 distinct primes.
    bool BoundaryRank(const Basis &columns, const Basis &faces, size_t upper, size_t &rank)
    {
        rank = 0;
        if (!upper || columns.empty()) return true;
        const set<uint64_t> rows(faces.begin(), faces.end());
        size_t tested = 0;
        for (uint32_t p = 2147483647; p > (1u << 30); p -= 2)
        {
            if (!IsPrime(p)) continue;
            const size_t current = RankModulo(columns, rows, p);
            if (current > rank) rank = current;
            ++tested;
            if (rank == upper || rank == columns.size() || tested > rank / 10)
                return true;
        }
        return false;
    }
}


bool CSecondaryCohomology::Compute2ndCohomFromSequences(const CInternalData &id)
{
    for (const auto &entry : unique_monoms)
    {
        const uint64_t target = entry.first;
        vector<uint64_t> gens;
        for (uint64_t g : id.GetSRgens())
            if ((g & target) == g) gens.push_back(g);

        vector<Basis> basis(gens.size() + 1);
        BuildBasis(gens, target, gens.size(), 0, 0, basis);
        vector<size_t> rank(basis.size() + 1, 0);
        for (size_t k = 1; k < basis.size(); ++k)
        {
            // The image lies in the kernel of the previous boundary.
            const size_t upper = basis[k-1].size() - rank[k-1];
            if (!BoundaryRank(basis[k], basis[k-1], upper, rank[k]) || rank[k] > upper)
            {
                ERR_OUT("Could not determine secondary boundary rank for " << id.Int64ToMonomial(target));
                return false;
            }
        }

        // Use the original power-set dimensions as an independent Euler
        // characteristic check. A zero sum alone never proves exactness.
        int64_t euler = 0;
        for (size_t i = 0; i < entry.second.c.size(); ++i)
        {
            const int64_t count = int64_t(entry.second.c[i]);
            euler += (int(i) + min_c_deg) % 2 ? -count : count;
        }

        // All nonzero degrees contribute simultaneously.
        for (size_t k = basis.size(); k-- > 0; )
        {
            const size_t factor = basis[k].size() - rank[k] - rank[k+1];
            if (!factor) continue;
            const int degree = int(CBits::CountBits(target)) - int(k);
            if (degree < 0 || size_t(degree) > id.GetDimension())
            {
                ERR_OUT("Invalid secondary degree for " << id.Int64ToMonomial(target));
                return false;
            }
            euler -= degree % 2 ? -int64_t(factor) : int64_t(factor);
            monoms.AddContribution(target, degree, factor);
        }
        if (euler != 0)
        {
            ERR_OUT("Secondary Euler characteristic mismatch for " << id.Int64ToMonomial(target));
            return false;
        }
    }
    unique_monoms.clear();
    return true;
}

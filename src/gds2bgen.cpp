// ===========================================================
//
// gds2bgen.cpp: format conversion between GDS and BGEN
//
// Copyright (C) 2018-2025    Xiuwen Zheng (zhengxwen@gmail.com)
//
// gds2bgen is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License Version 3 as
// published by the Free Software Foundation.
//
// gds2bgen is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU Lesser General Public License for more details.
//
// You should have received a copy of the GNU General Public License along
// with gds2bgen.
// If not, see <http://www.gnu.org/licenses/>.


#include <R_GDS_CPP.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#define class xclass
#define private xprivate
#include <R_ext/Connections.h>
#undef class
#undef private

#include "genfile/bgen/bgen.hpp"
#include <algorithm>
#include <fstream>
#include <map>


using namespace std;
using namespace CoreArray;
using namespace genfile;


// see BGEN_DIR in Makevars
static const char *bgen_version = "bgen_lib_v1.2.0";

// The ProbSetter structure is from bgen_to_vcf.cpp
// ProbSetter is a callback object appropriate for passing to bgen::read_genotype_data_block() or
// the synonymous method of genfile::bgen::View. See the comment in bgen.hpp above
// bgen::read_genotype_data_block(), or the bgen wiki for a description of the API.
// The purpose of this object is to store genotype probability values in the desired
// data structure (which here is a vector of vectors of doubles).
struct ProbSetter {
	typedef std::vector< std::vector< double > > Data ;
	ProbSetter( Data* result, std::vector< C_UInt8 >* ploidy ):
		phased( false ),
		num_allele( 0 ),
		max_ploidy( 0 ),
		m_result( result ),
		m_ploidy( ploidy ),
		m_sample_i(0)
	{}
		
	// Called once allowing us to set storage.
	void initialise( std::size_t number_of_samples, std::size_t number_of_alleles ) {
		m_result->clear() ;
		m_result->resize( number_of_samples ) ;
		m_ploidy->assign( number_of_samples, 0 ) ;
		num_allele = number_of_alleles ;
	}
	
	// If present with this signature, called once after initialise()
	// to set the minimum and maximum ploidy and numbers of probabilities among samples in the data.
	// This enables us to set up storage for the data ahead of time.
	void set_min_max_ploidy( uint32_t min_ploidy, uint32_t max_ploidy, uint32_t min_entries, uint32_t max_entries ) {
		for( std::size_t i = 0; i < m_result->size(); ++i ) {
			m_result->at( i ).reserve( max_entries ) ;
		}
	}
	
	// Called once per sample to determine whether we want data for this sample
	bool set_sample( std::size_t i ) {
		m_sample_i = i ;
		// Yes, here we want info for all samples.
		return true ;
	}
	
	// Called once per sample to set the number of probabilities that are present.
	void set_number_of_entries(
		std::size_t ploidy,
		std::size_t number_of_entries,
		genfile::OrderType order_type,
		genfile::ValueType value_type
	) {
		assert( value_type == genfile::eProbability ) ;
		// the phased status is the same for all samples of a variant
		phased = ( order_type == genfile::ePerPhasedHaplotypePerAllele ) ;
		m_ploidy->at( m_sample_i ) = ploidy ;  // between 0 and 63
		if( ploidy > max_ploidy ) max_ploidy = ploidy ;
		m_result->at( m_sample_i ).resize( number_of_entries ) ;
		m_entry_i = 0 ;
	}

	// Called once for each genotype (or haplotype) probability per sample.
	void set_value( uint32_t, double value ) {
		m_result->at( m_sample_i ).at( m_entry_i++ ) = value ;
	}

	// Ditto, but called if data is missing for this sample.
	void set_value( uint32_t, genfile::MissingValue value ) {
		// Here we encode missing probabilities with -1
		m_result->at( m_sample_i ).at( m_entry_i++ ) = -1 ;
	}

	// If present with this signature, called once after all data has been set.
	void finalise() {
		// nothing to do in this implementation.
	}

	// Whether the probabilities are stored per haplotype and allele
	bool phased ;
	// The number of alleles in the genotype data block
	std::size_t num_allele ;
	// The maximum ploidy among all samples
	std::size_t max_ploidy ;

private:
	Data* m_result ;
	std::vector< C_UInt8 >* m_ploidy ;
	std::size_t m_sample_i ;
	std::size_t m_entry_i ;
} ;



// ===================================================================== //

/// Progress object
class COREARRAY_DLL_LOCAL CProgress
{
public:
	CProgress();
	CProgress(C_Int64 count, SEXP conn);

	void Reset(C_Int64 count);
	void Forward(C_Int64 val);
	void ShowProgress();

protected:
	C_Int64 fTotalCount;  ///< the total number
	C_Int64 fCounter;  ///< the current counter
	double _start, _step;
	C_Int64 _hit;
	vector< pair<double, time_t> > _timer;
	time_t _start_time, _last_time, _last_check_time;
	Rconnection progress_conn;
};

static const int PROGRESS_BAR_CHAR_NUM = 50;
static const double S_MIN  =  60;
static const double S_HOUR =  60 * S_MIN;
static const double S_DAY  =  24 * S_HOUR;
static const double S_YEAR = 365 * S_DAY;

static const char *time_str(double s)
{
	if (R_FINITE(s))
	{
		static char buffer[64];
		if (s < S_MIN)
			snprintf(buffer, sizeof(buffer), "%.0fs", s);
		else if (s < S_HOUR)
			snprintf(buffer, sizeof(buffer), "%.1fm", s/S_MIN);
		else if (s < S_DAY)
			snprintf(buffer, sizeof(buffer), "%.1fh", s/S_HOUR);
		else if (s < S_YEAR)
			snprintf(buffer, sizeof(buffer), "%.1fd", s/S_DAY);
		else
			snprintf(buffer, sizeof(buffer), "%.1f years", s/S_YEAR);
		return buffer;
	} else
		return "---";
}

extern "C"
{
	static void chkIntFn(void *dummy) { R_CheckUserInterrupt(); }
}

static bool CheckInterrupt()
{
	// this will call the above in a top-level context so it won't longjmp-out of your context
	return (R_ToplevelExec(chkIntFn, NULL) == FALSE);
}

inline static void put_text(Rconnection conn, const char *fmt, ...)
{
	va_list args;
	va_start(args, fmt);
	(*conn->vfprintf)(conn, fmt, args);
	va_end(args);
}



CProgress::CProgress()
{
	fTotalCount = 0;
	fCounter = 0;
	progress_conn = NULL;
}

CProgress::CProgress(C_Int64 count, SEXP conn)
{
	fTotalCount = 0;
	fCounter = 0;
	progress_conn = (!conn || Rf_isNull(conn)) ? NULL : R_GetConnection(conn);
	Reset(count);
}

void CProgress::Reset(C_Int64 count)
{
	bool flag = (fTotalCount==0) || (fCounter > 0);
	fTotalCount = count;
	fCounter = 0;
	if (count > 0)
	{
		int n = 100;
		if (n > count) n = count;
		if (n < 1) n = 1;
		_start = _step = (double)count / n;
		_hit = (C_Int64)(_start);
		double percent = (double)fCounter / count;
		time_t s; time(&s);
		_start_time = _last_time = _last_check_time = s;
		_timer.clear();
		_timer.reserve(128);
		_timer.push_back(pair<double, time_t>(percent, s));
		if (flag) ShowProgress();
	}
}

void CProgress::Forward(C_Int64 val)
{
	if (fTotalCount > 0)
	{
		fCounter += val;
		if (fCounter >= _hit)
		{
			do {
				_start += _step;
				_hit = (C_Int64)(_start);
			} while (fCounter >= _hit);
			if (_hit > fTotalCount) _hit = fTotalCount;
			ShowProgress();
		}
		// check whether user interrupts
		time_t now; time(&now);
		if (difftime(now, _last_check_time) > 0.25)
		{
			_last_check_time = now;
			if (CheckInterrupt())
				throw ErrCoreArray("User interrupts!");
		}
	}
}

void CProgress::ShowProgress()
{
	if (fTotalCount > 0)
	{
		char bar[PROGRESS_BAR_CHAR_NUM + 1];
		double p = (double)fCounter / fTotalCount;
		int n = (int)round(p * PROGRESS_BAR_CHAR_NUM);
		memset(bar, '.', sizeof(bar));
		memset(bar, '=', n);
		if ((fCounter > 0) && (n < PROGRESS_BAR_CHAR_NUM))
			bar[n] = '>';
		bar[PROGRESS_BAR_CHAR_NUM] = 0;

		// ETC: estimated time to complete
		n = (int)_timer.size() - 20;  // 20% as a sliding window size
		if (n < 0) n = 0;

		time_t now; time(&now);
		_timer.push_back(pair<double, time_t>(p, now));

		// in seconds
		double interval = difftime(now, _last_time);
		double s = difftime(now, _timer[n].second);
		double diff = p - _timer[n].first;
		if (diff > 0)
			s = s / diff * (1 - p);
		else
			s = R_NaN;
		p *= 100;

		// show
		_last_time = now;
		if (fCounter >= fTotalCount)
		{
			s = difftime(_last_time, _start_time);
			if (!progress_conn)
				Rprintf("\r[%s] 100%%, completed, %s\n", bar, time_str(s));
			else {
				put_text(progress_conn, "[%s] 100%%, completed, %s\n", bar, time_str(s));
				(*progress_conn->fflush)(progress_conn);
			}
		} else if ((interval >= 5) || (fCounter <= 0))
		{
			if (!progress_conn)
				Rprintf("\r[%s] %2.0f%%, ETC: %s        ", bar, p, time_str(s));
			else {
				put_text(progress_conn, "[%s] %2.0f%%, ETC: %s\n", bar, p, time_str(s));
				(*progress_conn->fflush)(progress_conn);
			}
			// fflush(stdout);
		}
	}
}



/// The position in a bgen file for the error message, 'idx' is the index of the
/// variant starting from 1, or 0 for the header and sample identifiers
static string bgen_pos_text(size_t idx)
{
	if (idx <= 0) return "before the first variant";
	char buf[64];
	snprintf(buf, sizeof(buf), "at variant %lld", (long long)idx);
	return buf;
}


/// Throw an error since the file ends unexpectedly
static void throw_truncated(const char *filename, size_t idx)
{
	throw ErrCoreArray(
		"The bgen file '%s' is truncated or corrupted: unexpected end of file %s.",
		filename, bgen_pos_text(idx).c_str());
}


/// Call 'func' to read data from the bgen file, and give a clear error message
/// if it fails: the bgen library only throws "BGenError" without any detail, and
/// it does not check whether a genotype data block is fully read
template<typename FUNC>
static void read_bgen(istream &stream, const char *filename, size_t idx, FUNC func)
{
	bool ok = true;
	try {
		func();
	}
	catch (bgen::BGenError &) { ok = false; }
	catch (std::runtime_error &) { ok = false; }  // see genfile/assert.hpp
	catch (std::logic_error &) { ok = false; }    // e.g., an invalid length
	if (!stream) throw_truncated(filename, idx);
	if (!ok)
	{
		throw ErrCoreArray("Invalid or corrupted data %s in the bgen file '%s'.",
			bgen_pos_text(idx).c_str(), filename);
	}
}


/// Open a bgen file, and read the offset of the first variant and the header
static void open_bgen(ifstream &stream, const char *filename, uint32_t &offset,
	bgen::Context &context)
{
	stream.open(filename, ifstream::binary);
	if (!stream)
		throw ErrCoreArray("Can't open the file '%s'.", filename);

	// check the first bytes before calling the bgen library, since it allocates
	// memory according to the header size which could be any number if it is not
	// a bgen file: offset (4 bytes), header size (4), # of variants (4),
	// # of samples (4), magic number (4)
	genfile::byte_t head[20];
	stream.read((char*)head, sizeof(head));
	const size_t n = stream.gcount();
	if (n <= 0)
		throw ErrCoreArray("The file '%s' is empty.", filename);
	// four zero bytes are also allowed according to the bgen specification
	const bool has_magic = (n == sizeof(head)) && !memcmp(head+16, "bgen", 4);
	if (!has_magic && (n < sizeof(head) || memcmp(head+16, "\0\0\0\0", 4)))
		throw ErrCoreArray("The file '%s' is not a bgen file.", filename);
	uint32_t header_size;
	bgen::read_little_endian_integer(head, head + 4, &offset);
	bgen::read_little_endian_integer(head + 4, head + 8, &header_size);
	stream.seekg(0, ios::end);
	const bool truncated = (C_Int64)header_size + 4 > (C_Int64)stream.tellg();
	if (header_size < 20 || header_size > offset || (truncated && !has_magic))
	{
		throw ErrCoreArray("The file '%s' is not a bgen file, or its header is corrupted.",
			filename);
	}
	if (truncated) throw_truncated(filename, 0);

	// read the header
	stream.seekg(4);
	read_bgen(stream, filename, 0,
		[&]() { bgen::read_header_block(stream, &context); });
	const uint32_t layout = context.flags & bgen::e_Layout;
	if (layout > bgen::e_Layout2)
	{
		throw ErrCoreArray("Unsupported layout version (%d) in the bgen file '%s'.",
			int(layout >> 2), filename);
	}
}


extern "C"
{

/// Return true, if matching
inline static bool StrCaseCmp(const char *prefix, const char *txt, size_t nmax)
{
	while (*prefix && *txt && nmax>0)
	{
		if (toupper(*prefix) != toupper(*txt))
			return false;
		prefix ++; txt ++; nmax --;
	}
	return (*prefix == 0);
}


/// Remove the prefixes from the chromosome until none of them matches, e.g.,
/// "chr01" => "1"; but never return an empty string, e.g., "0" => "0"
static void remove_chr_prefix(string &chr, const vector<const char *> &prefix)
{
	for (size_t i=0; i < prefix.size(); )
	{
		const size_t n = strlen(prefix[i]);
		if (n > 0 && n < chr.size() && StrCaseCmp(prefix[i], chr.c_str(), chr.size()))
		{
			chr.erase(0, n);
			i = 0;  // check all prefixes again
		} else
			i ++;
	}
}


/// Skip a genotype data block by seeking, without reading its content.
/// bgen::ignore_genotype_data_block() reads the whole block, and it assumes a
/// wrong size for the uncompressed blocks of layout v1.2
static void skip_genotype_data_block(istream &stream, const bgen::Context &context)
{
	// the block size, see bgen::read_genotype_data_block()
	uint32_t size = 0;
	if ((context.flags & bgen::e_Layout) == bgen::e_Layout2 ||
		(context.flags & bgen::e_CompressedSNPBlocks) != bgen::e_NoCompression)
	{
		bgen::read_little_endian_integer(stream, &size);
	} else {
		size = 6 * context.number_of_samples;
	}
	// read the last byte, since seeking beyond the end of file is not an error
	if (size > 0)
	{
		stream.seekg(size - 1, ios::cur);
		stream.get();
	}
}


/// Set the missing genotypes for layout v1.1, in which a missing genotype is
/// stored as three zero probabilities, and the bgen library returns zeros
static void set_missing_layout1(vector<vector<double>> &probs)
{
	for (size_t i=0; i < probs.size(); i++)
	{
		vector<double> &p = probs[i];
		if (p.size()==3 && p[0]==0 && p[1]==0 && p[2]==0)
			p[0] = p[1] = p[2] = -1;
	}
}


/// Missing allele in the integer genotypes
static const C_UInt16 MISSING_ALLELE = 0xFFFF;


/// Convert the haplotype probabilities of phased diploid samples to genotype
/// probabilities, in the order of bgen: 00, 01, 11, 02, 12, 22, ...
/// 'haps' returns the most likely allele of each haplotype (2 x # of samples).
/// The other samples (not diploid) are not changed
static void hap_to_geno_prob(vector<vector<double>> &probs, const size_t n_allele,
	vector<C_UInt16> &haps)
{
	vector<double> h;
	for (size_t i=0; i < probs.size(); i++)
	{
		vector<double> &p = probs[i];
		// the number of probabilities = ploidy * n_allele
		if (p.size() != 2*n_allele) continue;
		h.assign(p.begin(), p.end());
		const double *h1 = &h[0], *h2 = &h[n_allele];
		p.clear();
		if (std::find(h.begin(), h.end(), -1) != h.end())
		{
			// missing
			p.resize(n_allele*(n_allele+1)/2, -1);
			haps[2*i] = haps[2*i+1] = MISSING_ALLELE;
		} else {
			for (size_t k=0; k < n_allele; k++)
			{
				for (size_t j=0; j < k; j++)
					p.push_back(h1[j]*h2[k] + h1[k]*h2[j]);
				p.push_back(h1[k]*h2[k]);
			}
			haps[2*i]   = std::max_element(h1, h1 + n_allele) - h1;
			haps[2*i+1] = std::max_element(h2, h2 + n_allele) - h2;
		}
	}
}


/// Get the most likely genotype 'g' from the genotype probabilities of a diploid
/// sample (in the order of bgen: 00, 01, 11, 02, 12, 22, ...), or the most likely
/// allele of a haploid sample (the second allele is missing as SeqArray does)
static void get_genotype(const vector<double> &p, int ploidy, C_UInt16 g[2])
{
	g[0] = g[1] = MISSING_ALLELE;
	if (ploidy < 1 || ploidy > 2 || p.empty() || p[0] == -1) return;
	if (ploidy == 2 && p.size() == 3)
	{
		// bi-allelic
		if (p[0] >= p[1])
		{
			g[0] = g[1] = (p[0] >= p[2]) ? 0 : 1;
		} else {
			g[0] = (p[1] > p[2]) ? 0 : 1;
			g[1] = 1;
		}
		return;
	}
	size_t i = std::max_element(p.begin(), p.end()) - p.begin();
	if (ploidy == 2)
	{
		// i = k*(k+1)/2 + j, where j <= k
		size_t k = 0;
		for (; i > k; k++) i -= k + 1;
		g[0] = i; g[1] = k;
	} else
		g[0] = i;
}


/// Get the dosage of the alternative allele 'a' (1, 2, ...) from the genotype
/// probabilities of a diploid sample, or the allele probabilities of a haploid
/// sample; NaN if missing or ploidy > 2
static double get_dosage(const vector<double> &p, int ploidy, size_t n_allele,
	size_t a)
{
	if (ploidy < 1 || ploidy > 2 || p.empty() || p[0] == -1) return R_NaN;
	if (a >= n_allele) return 0;  // no alternative allele
	if (ploidy == 1) return p[a];  // ranging from 0 to 1
	const size_t i = a*(a+1)/2;   // the index of the genotype 0/a
	double d = 2*p[i+a];
	for (size_t j=0; j < a; j++) d += p[i+j];
	for (size_t k=a+1; k < n_allele; k++) d += p[k*(k+1)/2 + a];
	return d;
}


/// Read the minimum and maximum ploidy of each variant (layout v1.2 only),
/// without reading and decompressing the whole genotype data block
class COREARRAY_DLL_LOCAL CPloidyReader
{
public:
	CPloidyReader(istream &stream, const char *filename, const bgen::Context &context):
		m_stream(stream), m_filename(filename), m_context(context), m_zstd(NULL),
		m_buffer(4096)
	{
		m_compression = context.flags & bgen::e_CompressedSNPBlocks;
		// file size
		const streampos pos = stream.tellg();
		stream.seekg(0, ios::end);
		m_file_size = stream.tellg();
		stream.seekg(pos);
		// decompression
		memset(&m_zlib, 0, sizeof(m_zlib));
		if (m_compression == bgen::e_ZlibCompression)
		{
			if (inflateInit(&m_zlib) != Z_OK)
				throw ErrCoreArray("Fail to initialize the zlib library.");
		} else if (m_compression == bgen::e_ZstdCompression)
		{
			m_zstd = ZSTD_createDStream();
			if (!m_zstd)
				throw ErrCoreArray("Fail to initialize the zstd library.");
		} else if (m_compression != bgen::e_NoCompression)
			throw ErrCoreArray("Unknown compression method in the bgen file.");
	}

	~CPloidyReader()
	{
		if (m_compression == bgen::e_ZlibCompression) inflateEnd(&m_zlib);
		if (m_zstd) ZSTD_freeDStream(m_zstd);
	}

	/// Get the ploidy from the genotype data block of the variant 'idx', and
	/// then move to the next variant
	void Read(size_t idx, int &min_ploidy, int &max_ploidy)
	{
		uint32_t size = 0;
		bgen::read_little_endian_integer(m_stream, &size);
		const C_Int64 pos = m_stream.tellg();
		if (!m_stream || pos + (C_Int64)size > m_file_size)
			throw_truncated(m_filename, idx);

		// # of samples (4 bytes), # of alleles (2), min ploidy (1), max ploidy (1)
		genfile::byte_t head[8];
		size_t n_head = 0;
		if (m_compression == bgen::e_NoCompression)
		{
			if (size >= sizeof(head))
			{
				m_stream.read((char*)head, sizeof(head));
				n_head = m_stream.gcount();
			}
		} else if (size >= 4)
		{
			uint32_t raw_size;  // not used
			bgen::read_little_endian_integer(m_stream, &raw_size);
			n_head = decompress(size - 4, head, sizeof(head));
		}

		uint32_t n_samp = 0;
		if (n_head == sizeof(head))
			bgen::read_little_endian_integer(head, head + 4, &n_samp);
		if (n_head != sizeof(head) || n_samp != m_context.number_of_samples)
		{
			throw ErrCoreArray("Invalid genotype data block at variant %lld in the bgen file '%s'.",
				(long long)idx, m_filename);
		}
		min_ploidy = head[6]; max_ploidy = head[7];
		m_stream.seekg(pos + (C_Int64)size);
	}

private:
	istream &m_stream;
	const char *m_filename;
	const bgen::Context &m_context;
	uint32_t m_compression;
	C_Int64 m_file_size;
	z_stream m_zlib;
	ZSTD_DStream *m_zstd;
	vector<char> m_buffer;

	/// Decompress the first 'n_out' bytes, return the number of bytes obtained
	size_t decompress(size_t n_in, genfile::byte_t *out, const size_t n_out)
	{
		if (m_zstd)
		{
			if (ZSTD_isError(ZSTD_initDStream(m_zstd))) return 0;
		} else {
			if (inflateReset(&m_zlib) != Z_OK) return 0;
		}
		size_t n = 0;
		while (n < n_out && n_in > 0)
		{
			const size_t m = std::min(n_in, m_buffer.size());
			m_stream.read(&m_buffer[0], m);
			if (!m_stream) break;
			n_in -= m;
			if (m_zstd)
			{
				ZSTD_inBuffer ib = { &m_buffer[0], m, 0 };
				ZSTD_outBuffer ob = { out, n_out, n };
				while (ib.pos < ib.size && ob.pos < ob.size)
				{
					const size_t r = ZSTD_decompressStream(m_zstd, &ob, &ib);
					if (ZSTD_isError(r)) return 0;
					if (r == 0) return ob.pos;  // the end of the frame
				}
				n = ob.pos;
			} else {
				m_zlib.next_in = (Bytef*)&m_buffer[0];
				m_zlib.avail_in = m;
				m_zlib.next_out = out + n;
				m_zlib.avail_out = n_out - n;
				const int r = inflate(&m_zlib, Z_SYNC_FLUSH);
				n = n_out - m_zlib.avail_out;
				if (r != Z_OK) return (r == Z_STREAM_END) ? n : 0;
			}
		}
		return n;
	}
};


/// Scan the ploidy of all variants in a bgen file, return a list of the minimum
/// ploidy, the maximum ploidy, and the number of variants
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_Ploidy(SEXP bgen_fn, SEXP Verbose)
{
	const char *filename = CHAR(STRING_ELT(bgen_fn, 0));
	const bool verbose = (Rf_asLogical(Verbose) == TRUE);
	COREARRAY_TRY

		// open the bgen file
		ifstream m_stream;
		uint32_t m_offset; // offset byte from top of bgen file
		bgen::Context m_context;
		open_bgen(m_stream, filename, m_offset, m_context);
		const size_t nVariant = m_context.number_of_variants;

		// (min, max) => the number of variants
		map<pair<int, int>, int> num;
		if ((m_context.flags & bgen::e_Layout) == bgen::e_Layout2)
		{
			// jump to the first variant data block
			m_stream.seekg(m_offset + 4);
			CPloidyReader reader(m_stream, filename, m_context);
			CProgress prog(verbose ? (C_Int64)nVariant : -1, R_NilValue);
			string chr, snpid, rsid;
			uint32_t position;
			for (size_t idx=1; idx <= nVariant; idx++)
			{
				pair<int, int> p;
				read_bgen(m_stream, filename, idx, [&]() {
					bgen::read_snp_identifying_data(m_stream, m_context,
						&snpid, &rsid, &chr, &position,
						[](size_t n) { }, [](size_t i, string const& allele) { });
					reader.Read(idx, p.first, p.second);
				});
				num[p] ++;
				prog.Forward(1);
			}
		} else if (nVariant > 0)
		{
			// always diploid in layout v1.1
			num[pair<int, int>(2, 2)] = nVariant;
		}

		// output
		PROTECT(rv_ans = NEW_LIST(3));
		for (int i=0; i < 3; i++)
			SET_ELEMENT(rv_ans, i, NEW_INTEGER(num.size()));
		int i = 0;
		for (auto it=num.begin(); it != num.end(); it++, i++)
		{
			INTEGER(VECTOR_ELT(rv_ans, 0))[i] = it->first.first;
			INTEGER(VECTOR_ELT(rv_ans, 1))[i] = it->first.second;
			INTEGER(VECTOR_ELT(rv_ans, 2))[i] = it->second;
		}
		UNPROTECT(1);

	COREARRAY_CATCH
}



/// Get the info of bgen file
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_Info(SEXP bgen_fn)
{
	// only need bgen library version information?
	if (Rf_isNull(bgen_fn)) return mkString(bgen_version);

	const char *filename = CHAR(STRING_ELT(bgen_fn, 0));
	COREARRAY_TRY

		// open the bgen file
		ifstream m_stream;
		uint32_t m_offset; // offset byte from top of bgen file
		// bgen::Context object holds information from the header block
		bgen::Context m_context;
		open_bgen(m_stream, filename, m_offset, m_context);

		// output
		uint32_t v;
		const char *s;
		const size_t nlist = 9;
		PROTECT(rv_ans = NEW_LIST(nlist));
			// the number of samples
			SET_ELEMENT(rv_ans, 0,
				ScalarInteger(m_context.number_of_samples));
			// the number of variants
			SET_ELEMENT(rv_ans, 1,
				ScalarInteger(m_context.number_of_variants));
			// compression
			v = m_context.flags & bgen::e_CompressedSNPBlocks;
			if (v == bgen::e_NoCompression)
				s = "";
			else if (v == bgen::e_ZlibCompression)
				s = "zlib";
			else if (v == bgen::e_ZstdCompression)
				s = "zstd";
			else
				s = "unknown";
			SET_ELEMENT(rv_ans, 2, mkString(s));
			// layout version
			v = m_context.flags & bgen::e_Layout2;
			if (v & bgen::e_Layout2)
				s = "v1.2";
			else
				s = "v1.1";
			SET_ELEMENT(rv_ans, 3, mkString(s));

			// sample IDs
			if (m_context.flags & bgen::e_SampleIdentifiers)
			{
				vector<string> id_lst;
				read_bgen(m_stream, filename, 0, [&]() {
					bgen::read_sample_identifier_block(m_stream, m_context,
						[&](string id) { id_lst.push_back(id); });
				});
				SEXP ss = NEW_CHARACTER(id_lst.size());
				SET_ELEMENT(rv_ans, nlist-1, ss);
				for (size_t i=0; i < id_lst.size(); i++)
					SET_STRING_ELT(ss, i, mkChar(id_lst[i].c_str()));
			}

			// pack information
			if ((m_context.flags & bgen::e_Layout2) &&
				m_context.number_of_samples>0 && m_context.number_of_variants>0)
			{
				// the first variant data block may not immediately follow the
				// header/sample-identifier blocks (e.g., UK Biobank bgen files)
				m_stream.seekg(m_offset + 4);
				// used for v1.2 only
				vector<genfile::byte_t> m_buffer1, m_buffer2;
				// variant info (unused)
				string chr, snpid, rsid, s;
				uint32_t position;
				bgen::v12::GenotypeDataBlock bk;
				read_bgen(m_stream, filename, 1, [&]() {
					bgen::read_snp_identifying_data(m_stream, m_context,
						&snpid, &rsid, &chr, &position,
						[](size_t n) { }, [](size_t i, string const& allele) { }
					);
					bgen::read_genotype_data_block(m_stream, m_context, &m_buffer1);
					if (!m_stream) return;  // truncated
					vector<genfile::byte_t> *buf = &m_buffer1;
					if ((m_context.flags & bgen::e_CompressedSNPBlocks) !=
						bgen::e_NoCompression)
					{
						bgen::uncompress_probability_data(m_context, m_buffer1, &m_buffer2);
						buf = &m_buffer2;
					}
					bk.initialise(m_context, &(*buf)[0], &(*buf)[0] + buf->size());
				});
				// unphased
				SET_ELEMENT(rv_ans, 4, ScalarLogical(!bk.phased));
				// bits
				SET_ELEMENT(rv_ans, 5, ScalarInteger(bk.bits));
				// ploidy.min
				SET_ELEMENT(rv_ans, 6, ScalarInteger(bk.ploidyExtent[0]));
				// ploidy.max
				SET_ELEMENT(rv_ans, 7, ScalarInteger(bk.ploidyExtent[1]));
			} else {
				SET_ELEMENT(rv_ans, 4, ScalarLogical(TRUE)); // unphased
				SET_ELEMENT(rv_ans, 5, ScalarInteger(8));    // bits
				SET_ELEMENT(rv_ans, 6, ScalarInteger(2));    // ploidy.min
				SET_ELEMENT(rv_ans, 7, ScalarInteger(2));    // ploidy.max
			}

		UNPROTECT(1);

	COREARRAY_CATCH
}



/// Import a bgen file, return the number of variants with ploidy > 2
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_Import(SEXP bgen_fn, SEXP gds_root, SEXP ChrPrefix,
	SEXP Start, SEXP Count, SEXP progfile, SEXP Verbose)
{
	const char *filename = CHAR(STRING_ELT(bgen_fn, 0));
	int start = Rf_asInteger(Start);
	if (start < 1) start = 1;
	int count = Rf_asInteger(Count);
	int verbose = Rf_asLogical(Verbose);
	if (verbose == NA_LOGICAL)
		Rf_error("'verbose' must be TRUE or FALSE.");

	COREARRAY_TRY

		// open the bgen file
		ifstream m_stream;
		uint32_t m_offset; // offset byte from top of bgen file
		// bgen::Context object holds information from the header block
		bgen::Context m_context;
		open_bgen(m_stream, filename, m_offset, m_context);
		// jump to the first variant data block
		m_stream.seekg(m_offset + 4);

		// GDS nodes
		PdAbstractArray Root = GDS_R_SEXP2Obj(gds_root, FALSE);

		PdAbstractArray varIdx = GDS_Node_Path(Root, "variant.id", TRUE);
		PdAbstractArray varChr = GDS_Node_Path(Root, "chromosome", TRUE);
		PdAbstractArray varPos = GDS_Node_Path(Root, "position", TRUE);
		PdAbstractArray varRSID = GDS_Node_Path(Root, "annotation/id", TRUE);
		PdAbstractArray varAllele = GDS_Node_Path(Root, "allele", TRUE);

		PdAbstractArray varQual = GDS_Node_Path(Root, "annotation/qual", TRUE);
		PdAbstractArray varFilter = GDS_Node_Path(Root, "annotation/filter", TRUE);

		PdAbstractArray varGeno = GDS_Node_Path(Root, "genotype/data", FALSE);
		PdAbstractArray varGenoLen = GDS_Node_Path(Root, "genotype/@data", FALSE);
		PdAbstractArray varPhase = GDS_Node_Path(Root, "phase/data", FALSE);

		PdAbstractArray varDS = GDS_Node_Path(Root, "annotation/format/DS/data", FALSE);
		PdAbstractArray varDSLen = GDS_Node_Path(Root, "annotation/format/DS/@data", FALSE);

		PdAbstractArray varGP = GDS_Node_Path(Root, "annotation/format/GP/data", FALSE);
		PdAbstractArray varGPLen = GDS_Node_Path(Root, "annotation/format/GP/@data", FALSE);

		// initialize
		string chr, snpid, rsid, s;
		uint32_t position;
		vector<string> alleles;

		// chromosome coding prefix
		vector<const char *> ChrPref;
		for (size_t i=0; i < Rf_length(ChrPrefix); i++)
		{
			const char *s = CHAR(STRING_ELT(ChrPrefix, i));
			if (*s) ChrPref.push_back(s);  // an empty prefix has no effect
		}

		// skip
		for (int idx=1; idx < start; idx++)
		{
			read_bgen(m_stream, filename, idx, [&]() {
				bgen::read_snp_identifying_data(m_stream, m_context,
					&snpid, &rsid, &chr, &position,
					[&alleles](size_t n) { alleles.resize(n); },
					[&alleles](size_t i, string const& allele) { alleles.at(i) = allele; });
				skip_genotype_data_block(m_stream, m_context);
			});
		}
		// the number of variants computed
		if (count < 0)
			count = m_context.number_of_variants - start + 1;

		// buffers, these are used as working space by bgen implementation
		vector<vector<double>> probs;
		vector<genfile::byte_t> m_buffer1, m_buffer2;
		const size_t nSamp = m_context.number_of_samples;
		const bool layout1 = (m_context.flags & bgen::e_Layout) == bgen::e_Layout1;
		C_Int32 I32;
		double F64;
		vector<double> F64s(nSamp);
		vector<C_UInt8> I8s(nSamp*2);
		vector<C_UInt16> Geno(nSamp*2);    // integer genotypes
		vector<C_UInt8> Phases(nSamp);
		vector<C_UInt8> Ploidy(nSamp);
		int n_high_ploidy = 0;    // the number of variants with ploidy > 2
		// progress information
		CProgress prog((verbose || !Rf_isNull(progfile)) ? count : -1, progfile);

		// for-loop
		for (size_t idx=start; count > 0; idx++, count--)
		{
			read_bgen(m_stream, filename, idx, [&]() {
				bgen::read_snp_identifying_data(m_stream, m_context,
					&snpid, &rsid, &chr, &position,
					[&alleles](size_t n) { alleles.resize(n); },
					[&alleles](size_t i, string const& allele) { alleles.at(i) = allele; });
				if (alleles.empty()) throw bgen::BGenError();
			});
			// variant.id
			I32 = idx;
			GDS_Array_AppendData(varIdx, 1, &I32, svInt32);

			// chromosome
			remove_chr_prefix(chr, ChrPref);
			GDS_Array_AppendData(varChr, 1, &chr, svStrUTF8);

			// position
			I32 = position;
			GDS_Array_AppendData(varPos, 1, &I32, svInt32);
			// ID
			GDS_Array_AppendData(varRSID, 1, &rsid, svStrUTF8);
			// REF, ALT
			s = alleles[0];
			for (size_t i=1; i < alleles.size(); i++)
			{
				s.append(1, ',');
				s.append(alleles[i]);
			}
			GDS_Array_AppendData(varAllele, 1, &s, svStrUTF8);
			// QUAL
			F64 = R_NaN;
			GDS_Array_AppendData(varQual, 1, &F64, svFloat64);
			// FILTER
			I32 = NA_INTEGER;
			GDS_Array_AppendData(varFilter, 1, &I32, svInt32);

			// read probs
			ProbSetter setter(&probs, &Ploidy);
			const size_t n_allele = alleles.size();
			read_bgen(m_stream, filename, idx, [&]() {
				bgen::read_and_parse_genotype_data_block<ProbSetter>(m_stream,
					m_context, setter, &m_buffer1, &m_buffer2);
				if (!m_stream) return;  // truncated
				if (setter.num_allele != n_allele) throw bgen::BGenError();
			});
			if (setter.max_ploidy > 2) n_high_ploidy ++;
			// missing genotypes in layout v1.1
			if (layout1) set_missing_layout1(probs);
			// phased haplotypes ==> genotype probabilities
			const bool phased = setter.phased;
			if (phased)
				hap_to_geno_prob(probs, n_allele, Geno);

			// integer genotypes
			if (varGeno)
			{
				if (setter.max_ploidy > 2)
				{
					throw ErrCoreArray(
						"Integer genotypes (geno=TRUE) are not available for ploidy > 2: "
						"the ploidy is %d at variant %lld in the bgen file '%s'.",
						(int)setter.max_ploidy, (long long)idx, filename);
				}
				for (size_t i=0; i < nSamp; i++)
				{
					// phased genotypes of diploid samples are from hap_to_geno_prob()
					if (!phased || Ploidy[i] != 2)
						get_genotype(probs[i], Ploidy[i], &Geno[2*i]);
					// no phase for haploid as SeqArray does
					Phases[i] = (phased && Ploidy[i] == 2) ? 1 : 0;
				}
				// write integer genotypes, 2 bits for each row, and the largest
				// number is reserved for missing
				I32 = 0;
				do {
					for (size_t i=0; i < I8s.size(); i++)
						I8s[i] = (Geno[i] >> (2*I32)) & 0x03;
					GDS_Array_AppendData(varGeno, I8s.size(), &I8s[0], svUInt8);
					I32 ++;
				} while ((n_allele + 1) > (size_t(1) << (2*I32)));
				// write data size
				GDS_Array_AppendData(varGenoLen, 1, &I32, svInt32);
				// write phase
				GDS_Array_AppendData(varPhase, nSamp, &Phases[0], svUInt8);
			}

			// dosages
			if (varDS)
			{
				// write dosages, one for each alternative allele
				I32 = (n_allele > 2) ? (n_allele - 1) : 1;
				for (int a=1; a <= I32; a++)
				{
					for (size_t i=0; i < nSamp; i++)
						F64s[i] = get_dosage(probs[i], Ploidy[i], n_allele, a);
					GDS_Array_AppendData(varDS, nSamp, &F64s[0], svFloat64);
				}
				// write data size
				GDS_Array_AppendData(varDSLen, 1, &I32, svInt32);
			}

			// genotype probabilities
			if (varGP)
			{
				// find the max length
				size_t max_len = 0;
				for (size_t i=0; i < nSamp; i++)
				{
					if (max_len < probs[i].size())
						max_len = probs[i].size();
				}
				// write prob
				for (size_t j=(max_len>=2)?1:0; j < max_len; j++)
				{
					for (size_t i=0; i < nSamp; i++)
					{
						vector<double> &p = probs[i];
						F64s[i] = (j<p.size() && p[j]!=-1) ? p[j] : R_NaN;
					}
					GDS_Array_AppendData(varGP, nSamp, &F64s[0], svFloat64);
				}
				// write data size, i.e., the number of rows stored above
				I32 = (max_len >= 2) ? (max_len - 1) : max_len;
				GDS_Array_AppendData(varGPLen, 1, &I32, svInt32);
			}

			prog.Forward(1);
		}

		rv_ans = ScalarInteger(n_high_ploidy);

	COREARRAY_CATCH
}



// ===================================================================== //
// Format conversion from GDS to BGEN (single-threaded writer)
//
// The writer keeps an output file stream open across multiple .Call()s via
// an R external pointer:
//     SEQ_BGEN_ExportBegin() -> writes the offset/header/sample-id blocks
//     SEQ_BGEN_ExportData()  -> appends a block of (bi-allelic) variants
//     SEQ_BGEN_ExportEnd()   -> flushes & closes the stream
// Only bi-allelic, haploid or diploid data (BGEN layout v1.2) is supported.

/// The on-disk BGEN writer state attached to an R external pointer
struct CBGenWriter
{
	std::ofstream stream;     ///< the output file stream
	bgen::Context context;    ///< the BGEN header context
	int bits;                 ///< the number of bits per probability
	int level;                ///< the compression level (zlib: 1..9, zstd: 1..22)
	std::string filename;     ///< the output file name
	C_Int64 nvar_written;     ///< the number of variants written so far
	std::vector<genfile::byte_t> buf_id, buf1, buf2, buf3;  ///< working buffers
};

/// Free the writer object when the external pointer is garbage-collected
static void bgen_writer_finalizer(SEXP ptr)
{
	CBGenWriter *w = (CBGenWriter *)R_ExternalPtrAddr(ptr);
	if (w)
	{
		if (w->stream.is_open()) w->stream.close();
		delete w;
		R_ClearExternalPtr(ptr);
	}
}

static CBGenWriter *get_bgen_writer(SEXP ptr)
{
	CBGenWriter *w = (CBGenWriter *)R_ExternalPtrAddr(ptr);
	if (!w) throw ErrCoreArray("The BGEN writer has been closed.");
	return w;
}


/// Create a BGEN file and write the header; return an external pointer
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_ExportBegin(SEXP OutFN, SEXP NSamp,
	SEXP NVariant, SEXP SampleID, SEXP Bits, SEXP Compress, SEXP Level)
{
	const char *filename = CHAR(STRING_ELT(OutFN, 0));
	const int nSamp = Rf_asInteger(NSamp);
	const int nVariant = Rf_asInteger(NVariant);
	const int bits = Rf_asInteger(Bits);
	const char *compress = CHAR(STRING_ELT(Compress, 0));
	const int level = Rf_asInteger(Level);

	COREARRAY_TRY

		if (nSamp <= 0)
			throw ErrCoreArray("No sample to export.");
		if (bits < 1 || bits > 32)
			throw ErrCoreArray("'bits' should be between 1 and 32.");

		CBGenWriter *w = new CBGenWriter;
		w->filename = filename;
		w->bits = bits;
		w->level = level;
		w->nvar_written = 0;

		// compression flag
		uint32_t cflag;
		if (!strcmp(compress, "none") || !compress[0])
			cflag = bgen::e_NoCompression;
		else if (!strcmp(compress, "zlib"))
			cflag = bgen::e_ZlibCompression;
		else if (!strcmp(compress, "zstd"))
			cflag = bgen::e_ZstdCompression;
		else
			throw ErrCoreArray("'compress' should be 'zlib', 'zstd' or 'none'.");

		// sample identifiers (NULL for anonymized output)
		bool has_sample_id = !Rf_isNull(SampleID);
		std::vector<std::string> sample_ids;
		if (has_sample_id)
		{
			if (Rf_length(SampleID) != nSamp)
				throw ErrCoreArray("'sample.id' should match the number of samples.");
			sample_ids.reserve(nSamp);
			for (int i=0; i < nSamp; i++)
				sample_ids.push_back(CHAR(STRING_ELT(SampleID, i)));
		}

		// set up the header context (BGEN layout v1.2)
		w->context.number_of_samples = nSamp;
		w->context.number_of_variants = nVariant;
		w->context.magic = "bgen";
		w->context.free_data = "";
		w->context.flags = bgen::e_Layout2 | cflag |
			(has_sample_id ? bgen::e_SampleIdentifiers : 0);

		// compute the offset = header block + optional sample-id block
		uint32_t offset = w->context.header_size();
		if (has_sample_id)
		{
			offset += 8;
			for (int i=0; i < nSamp; i++)
				offset += 2 + sample_ids[i].size();
		}

		// open the file & write the leading blocks
		w->stream.open(filename, std::ofstream::binary);
		if (!w->stream)
			throw ErrCoreArray("Can't create the file '%s'.", filename);
		bgen::write_offset(w->stream, offset);
		bgen::write_header_block(w->stream, w->context);
		if (has_sample_id)
			bgen::write_sample_identifier_block(w->stream, w->context, sample_ids);

		// wrap in an external pointer with a finalizer
		rv_ans = R_MakeExternalPtr(w, R_NilValue, R_NilValue);
		PROTECT(rv_ans);
		R_RegisterCFinalizerEx(rv_ans, bgen_writer_finalizer, TRUE);
		UNPROTECT(1);

	COREARRAY_CATCH
}


/// Get the ploidy from the three values of a sample in SEQ_BGEN_ExportData(),
/// return 0 if it is missing
inline static int get_export_ploidy(const double p[3], bool phased)
{
	if (p[0] != p[0]) return 0;
	if (phased) return (p[1] != p[1]) ? 1 : 2;
	if (p[1] != p[1]) return 0;
	return (p[2] != p[2]) ? 1 : 2;
}


/// Append a block of bi-allelic variants to the BGEN file
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_ExportData(SEXP Ptr, SEXP Chr, SEXP Pos,
	SEXP RSID, SEXP Ref, SEXP Alt, SEXP Prob, SEXP Phased)
{
	COREARRAY_TRY

		CBGenWriter *w = get_bgen_writer(Ptr);
		bgen::Context &ctx = w->context;
		const size_t nSamp = ctx.number_of_samples;
		const size_t nVar = Rf_xlength(Pos);

		// Prob is a numeric array, dim = c(3, nSamp, nVar), column-major:
		// (ref-hom, het, alt-hom) for diploid, (ref, alt, NaN) for haploid, and
		// all NaN for missing; if a variant is phased, they are the probabilities
		// of alt on each haplotype: (hap1, hap2, unused) for diploid,
		// (hap1, NaN, unused) for haploid, and (NaN, NaN, unused) for missing
		double *prob = REAL(Prob);
		if ((size_t)Rf_xlength(Prob) != 3 * nSamp * nVar)
			throw ErrCoreArray("Internal: 'prob' has an unexpected length.");
		// whether each variant is phased, a logical vector
		if ((size_t)Rf_xlength(Phased) != nVar)
			throw ErrCoreArray("Internal: 'phased' has an unexpected length.");

		// the bgen library always uses a fixed compression level (9 for zlib, 17
		// for zstd), so it writes uncompressed blocks which are compressed here
		const uint32_t compression = ctx.flags & bgen::e_CompressedSNPBlocks;
		bgen::Context raw_ctx = ctx;
		raw_ctx.flags &= ~uint32_t(bgen::e_CompressedSNPBlocks);

		const uint16_t nAlleles = 2;
		for (size_t v=0; v < nVar; v++)
		{
			std::string chr = CHAR(STRING_ELT(Chr, v));
			std::string rsid = CHAR(STRING_ELT(RSID, v));
			std::string ref = CHAR(STRING_ELT(Ref, v));
			std::string alt = CHAR(STRING_ELT(Alt, v));
			uint32_t position = (uint32_t)(INTEGER(Pos)[v]);
			std::string alleles[2] = { ref, alt };

			// variant identifying data (SNPID left empty; RSID from annotation/id)
			bgen::write_snp_identifying_data(&w->buf_id, ctx,
				std::string(), rsid, chr, position, nAlleles,
				[&alleles](uint16_t i) -> std::string { return alleles[i]; });
			w->stream.write((const char *)&w->buf_id[0], w->buf_id.size());

			// genotype probability data block
			bgen::GenotypeDataBlockWriter writer(&w->buf1, &w->buf2, raw_ctx, w->bits);
			writer.initialise(nSamp, nAlleles);
			double *p = prob + 3 * nSamp * v;
			const bool phased = (LOGICAL(Phased)[v] == TRUE);
			// the ploidy of missing genotypes is unknown: haploid if all of the
			// other samples are haploid, otherwise diploid
			size_t n_hap = 0, n_dip = 0;
			for (size_t i=0; i < nSamp; i++)
			{
				const int ploidy = get_export_ploidy(p + 3*i, phased);
				if (ploidy == 1) n_hap++; else if (ploidy == 2) n_dip++;
			}
			const int miss_ploidy = (n_hap > 0 && n_dip == 0) ? 1 : 2;
			for (size_t i=0; i < nSamp; i++, p+=3)
			{
				int ploidy = get_export_ploidy(p, phased);
				const bool missing = (ploidy == 0);
				if (missing) ploidy = miss_ploidy;
				// the number of probabilities
				const int n = phased ? 2*ploidy : ploidy + 1;
				writer.set_sample(i);
				writer.set_number_of_entries(ploidy, n, phased ?
					genfile::ePerPhasedHaplotypePerAllele : genfile::ePerUnorderedGenotype,
					genfile::eProbability);
				if (missing)
				{
					for (int e=0; e < n; e++)
						writer.set_value(e, genfile::MissingValue());
				} else if (phased)
				{
					// ref and alt on each haplotype
					for (int h=0; h < ploidy; h++)
					{
						double x = p[h];
						if (x < 0) x = 0; else if (x > 1) x = 1;
						writer.set_value(2*h, 1 - x);
						writer.set_value(2*h + 1, x);
					}
				} else {
					// clamp to [0,1] and renormalize so the probs sum to 1
					double g[3];
					double s = 0;
					for (int e=0; e < n; e++)
					{
						double x = p[e];
						if (x < 0) x = 0; else if (x > 1) x = 1;
						g[e] = x; s += x;
					}
					for (int e=0; e < n; e++)
					{
						if (s > 0) g[e] /= s; else g[e] = (e == 0) ? 1 : 0;
						writer.set_value(e, g[e]);
					}
				}
			}
			writer.finalise();
			// the data size (4 bytes) followed by the data
			std::pair<genfile::byte_t const*, genfile::byte_t const*> r = writer.repr();
			// the bgen library always sets the phased flag if all samples are haploid
			const_cast<genfile::byte_t*>(r.first)[4 + 8 + nSamp] = phased ? 1 : 0;
			if (compression != bgen::e_NoCompression)
			{
				// compressed size + 4, uncompressed size, and compressed data
				vector<genfile::byte_t> &z = w->buf3;
				const genfile::byte_t *raw = r.first + 4;
				if (compression == bgen::e_ZlibCompression)
					genfile::zlib_compress(raw, r.second, &z, 8, w->level);
				else
					genfile::zstd_compress(raw, r.second, &z, 8, w->level);
				bgen::write_little_endian_integer(&z[0], &z[0]+4, uint32_t(z.size()-4));
				bgen::write_little_endian_integer(&z[0]+4, &z[0]+8, uint32_t(r.second-raw));
				r.first = &z[0]; r.second = &z[0] + z.size();
			}
			w->stream.write((const char *)r.first, r.second - r.first);

			w->nvar_written++;
		}

	COREARRAY_CATCH
}


/// Flush and close the BGEN file
COREARRAY_DLL_EXPORT SEXP SEQ_BGEN_ExportEnd(SEXP Ptr)
{
	COREARRAY_TRY

		CBGenWriter *w = get_bgen_writer(Ptr);
		w->stream.flush();
		if (!w->stream)
			throw ErrCoreArray("Error writing to '%s'.", w->filename.c_str());
		C_Int64 expected = w->context.number_of_variants;
		C_Int64 got = w->nvar_written;
		w->stream.close();
		// detach: free now instead of waiting for GC
		delete w;
		R_ClearExternalPtr(Ptr);
		if (got != expected)
			throw ErrCoreArray("Wrote %lld variants but the header declared %lld.",
				(long long)got, (long long)expected);

	COREARRAY_CATCH
}



/// Initialize the package
COREARRAY_DLL_EXPORT void R_init_gds2bgen(DllInfo *info)
{
	#define CALL(name, num)	   { #name, (DL_FUNC)&name, num }
	static R_CallMethodDef callMethods[] =
	{
		CALL(SEQ_BGEN_Info, 1),
		CALL(SEQ_BGEN_Ploidy, 2),
		CALL(SEQ_BGEN_Import, 7),
		CALL(SEQ_BGEN_ExportBegin, 7),
		CALL(SEQ_BGEN_ExportData, 8),
		CALL(SEQ_BGEN_ExportEnd, 1),
		{ NULL, NULL, 0 }
	};
	R_registerRoutines(info, NULL, callMethods, NULL, NULL);
	Init_GDS_Routines();
}

} // extern "C"

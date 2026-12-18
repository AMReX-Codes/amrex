
#include <AMReX_FabArrayUtility.H>
#include <AMReX_FPC.H>
#include <AMReX_IOFormat.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <locale>
#include <vector>
#include <utility>

namespace amrex {

namespace {
    const char *TheMultiFabHdrFileSuffix = "_H";
    const char *FabFileSuffix = "_D_";
    const char *TheFabOnDiskPrefix = "FabOnDisk:";

    // Read "value," from a header with strtod. Unlike operator>>, it reads inf
    // and nan, and subnormal numbers with every standard library.
    Real read_header_real (std::istream& is, const char* errmsg)
    {
        std::string tok;
        is >> std::ws;
        std::getline(is, tok, ',');
        char* end = nullptr;
        double d = std::strtod(tok.c_str(), &end); // double for values beyond float
        bool ok = !is.eof() && (end != tok.c_str()) && (*end == '\0');
        if (!ok && !is.eof()) {
            // strtod uses the decimal point of the C locale, which the program
            // may have changed. A stream in the classic locale always uses '.'.
            std::istringstream iss(tok);
            iss.imbue(std::locale::classic());
            iss >> d;
            ok = !iss.fail() && (iss >> std::ws).eof();
        }
        if (!ok) {
            amrex::Error(errmsg);
        }
        return static_cast<Real>(d);
    }
}

#ifdef AMREX_USE_GPU
namespace {
    // Min and max over the valid box of every local FAB and component.  Result
    // nc*L+n is for component n of local FAB L.  This is not inlined because
    // nvcc does not allow extended lambdas in constructors.
    Vector<GpuTuple<Real,Real>> device_minmax (const FabArray<FArrayBox>& mf)
    {
        auto const& ma = mf.const_arrays();
        return ParReducePerBoxComp(TypeList<ReduceOpMin,ReduceOpMax>{}, TypeList<Real,Real>{},
                                   mf, IntVect(0), mf.nComp(),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept -> GpuTuple<Real,Real>
        {
            Real const x = ma[b](i,j,k,n);
            return {x, x};
        });
    }
}
#endif

std::map<std::string, VisMF::PersistentIFStream> VisMF::persistentIFStreams;

int VisMF::verbose(0);
VisMF::Header::Version VisMF::currentVersion(VisMF::Header::Version_v1);
bool VisMF::groupSets(false);
bool VisMF::setBuf(true);
bool VisMF::useSingleRead(false);
bool VisMF::useSingleWrite(false);
bool VisMF::checkFilePositions(false);
bool VisMF::usePersistentIFStreams(false);
bool VisMF::useSynchronousReads(false);
bool VisMF::useDynamicSetSelection(true);
bool VisMF::allowSparseWrites(true);
bool VisMF::noFlushAfterWrite(false);
bool VisMF::barrierAfterLevel(false);

Long VisMFBuffer::ioBufferSize(VisMF::IO_Buffer_Size);

//
// Set these in Initialize().
//
int VisMF::nOutFiles(256);
int VisMF::nMFFileInStreams(4);

namespace
{
    bool initialized = false;

#ifdef AMREX_USE_MPI
    void NItemsPerBin (int totalItems, Vector<int> &binCounts)
    {
        if(binCounts.empty()) {
            return;
        }
        int countForAll = static_cast<int>(totalItems / binCounts.size());
        int remainder = static_cast<int>(totalItems % binCounts.size());
        for(int & binCount : binCounts) {
            binCount = countForAll;
        }
        for(int i(0); i < remainder; ++i) {
            ++binCounts[i];
        }
    }
#endif

    std::vector<std::pair<std::weak_ptr<BARef>, std::weak_ptr<DMRef>>> s_layout_cache;

    DistributionMapping vismf_make_dm (BoxArray& ba)
    {
        auto& ba_ref = ba.getSharedRef();

        std::shared_ptr<DMRef> dm_ref;
        int ielem = -1;
        for (auto it = s_layout_cache.begin(); it != s_layout_cache.end(); ) {
            auto cached_ba = it->first.lock();
            if (cached_ba) {
                if (cached_ba->m_abox == ba_ref->m_abox) {
                    ba_ref = std::move(cached_ba);
                    dm_ref = it->second.lock();
                    ielem = int(std::distance(s_layout_cache.begin(), it));
                    break;
                }
                ++it;
            } else { // expired
                it = s_layout_cache.erase(it);
            }
        }

        auto have_dm_in_cache = bool(dm_ref);
        ParallelDescriptor::ReduceBoolAnd(have_dm_in_cache);
        if (have_dm_in_cache) {
            return DistributionMapping{std::move(dm_ref)};
        } else {
            DistributionMapping dm{ba};
            if (ielem >= 0) {
                s_layout_cache[ielem].first = ba.getWeakRef();
                s_layout_cache[ielem].second = dm.getWeakRef();
            } else {
                s_layout_cache.emplace_back(ba.getWeakRef(), dm.getWeakRef());
            }
            return dm;
        }
    }
}

void
VisMF::Initialize ()
{
    if(initialized) {
      return;
    }
    //
    // Use the same defaults as in Amr.cpp.
    //
    VisMF::SetNOutFiles(nOutFiles);

    VisMF::SetMFFileInStreams(nMFFileInStreams);

    amrex::ExecOnFinalize(VisMF::Finalize);

    ParmParse pp("vismf");
    pp.query("verbose", "v",verbose);

    int headerVersion(currentVersion);
    pp.query("headerversion", headerVersion);
    if(headerVersion != currentVersion) {
      currentVersion = static_cast<VisMF::Header::Version> (headerVersion);
    }

    pp.query("groupsets", groupSets);
    pp.query("setbuf", setBuf);
    pp.query("usesingleread", useSingleRead);
    pp.query("usesinglewrite", useSingleWrite);
    pp.query("checkfilepositions", checkFilePositions);
    pp.query("usepersistentifstreams", usePersistentIFStreams);
    pp.query("usesynchronousreads", useSynchronousReads);
    pp.query("usedynamicsetselection", useDynamicSetSelection);
    pp.query("iobuffersize", ioBufferSize);
    pp.query("allowsparsewrites", allowSparseWrites);
    pp.query("noflushafterwrite", noFlushAfterWrite);
    pp.query("barrierafterlevel", barrierAfterLevel);

    initialized = true;
}

void
VisMF::Finalize ()
{
    initialized = false;
    s_layout_cache.clear();
}

void
VisMF::SetNOutFiles (int noutfiles, MPI_Comm comm)
{
    nOutFiles = std::max(1, std::min(ParallelDescriptor::NProcs(comm), noutfiles));
}

void
VisMF::SetMFFileInStreams (int nstreams, MPI_Comm comm)
{
    nMFFileInStreams = std::max(1, std::min(ParallelDescriptor::NProcs(comm), nstreams));
}

int
VisMF::GetNOutFiles()
{
    return nOutFiles;
}

std::ostream&
operator<< (std::ostream& os, const VisMF::FabOnDisk& fod)
{
    os << TheFabOnDiskPrefix << ' ' << fod.m_name << ' ' << fod.m_head;

    if( ! os.good()) {
        amrex::Error("Write of VisMF::FabOnDisk failed");
    }

    return os;
}

std::istream&
operator>> (std::istream& is, VisMF::FabOnDisk& fod)
{
    std::string str;
    is >> str;

    BL_ASSERT(str == TheFabOnDiskPrefix);

    is >> fod.m_name;
    is >> fod.m_head;

    if( ! is.good()) {
        amrex::Error("Read of VisMF::FabOnDisk failed");
    }

    return is;
}

std::ostream&
operator<< (std::ostream&                  os,
            const Vector<VisMF::FabOnDisk>& fa)
{
    Long i(0), N(fa.size());

    os << N << '\n';

    for( ; i < N; ++i) {
        os << fa[i] << '\n';
    }

    if( ! os.good()) {
        amrex::Error("Write of Vector<VisMF::FabOnDisk> failed");
    }

    return os;
}

std::istream&
operator>> (std::istream&            is,
            Vector<VisMF::FabOnDisk>& fa)
{
    Long i(0), N;

    is >> N;
    BL_ASSERT(N >= 0 && N < std::numeric_limits<Long>::max());

    fa.resize(N);

    for ( ; i < N; ++i) {
        is >> fa[i];
    }

    if( ! is.good()) {
        amrex::Error("Read of Vector<VisMF::FabOnDisk> failed");
    }

    return is;
}

namespace {

std::ostream&
operator<< (std::ostream&               os,
            const Vector< Vector<Real> >& ar)
{
    Long i(0), N(ar.size()), M = (N == 0) ? 0 : ar[0].size();

    os << N << ',' << M << '\n';

    for( ; i < N; ++i) {
        BL_ASSERT(ar[i].size() == M);

        for(Long j(0); j < M; ++j) {
            os << ar[i][j] << ',';
        }
        os << '\n';
    }

    if( ! os.good()) {
        amrex::Error("Write of Vector<Vector<Real>> failed");
    }

    return os;
}

std::istream&
operator>> (std::istream&         is,
            Vector< Vector<Real> >& ar)
{
    char ch;
    Long i(0), N, M;

    is >> N >> ch >> M;

    if( N < 0 || N > std::numeric_limits<Long>::max()/2 ) {
      amrex::Error("Expected a positive integer, N, got something else");
    }
    if( M < 0 || M > std::numeric_limits<Long>::max()/2 ) {
      amrex::Error("Expected a positive integer, M, got something else");
    }
    if( ch != ',' ) {
      amrex::Error("Expected a ',' got something else");
    }

    ar.resize(N);

    for( ; i < N; ++i) {
        ar[i].resize(M);

        for(Long j = 0; j < M; ++j) {
            ar[i][j] = read_header_real(is, "Expected a number followed by ',' got something else");
        }
    }

    if( ! is.good()) {
        amrex::Error("Read of Vector<Vector<Real>> failed");
    }

    return is;
}

}

std::ostream&
operator<< (std::ostream        &os,
            const VisMF::Header &hd)
{
    //
    // Up the precision for the Reals in m_min and m_max.
    // Force it to be written in scientific notation to match fParallel code.
    //
    IOFormatSaver iofmtsaver(os);
    os.setf(std::ios::floatfield, std::ios::scientific);
    os.precision(17);

    os << hd.m_vers     << '\n';
    os << int(hd.m_how) << '\n';
    os << hd.m_ncomp    << '\n';
    if (hd.m_ngrow == hd.m_ngrow[0]) {
        os << hd.m_ngrow[0] << '\n';
    } else {
        os << hd.m_ngrow    << '\n';
    }

    hd.m_ba.writeOn(os); os << '\n';

    os << hd.m_fod      << '\n';

    if(hd.m_vers == VisMF::Header::Version_v1 ||
       hd.m_vers == VisMF::Header::NoFabHeaderMinMax_v1)
    {
      os << hd.m_min      << '\n';
      os << hd.m_max      << '\n';
    }

    if(hd.m_vers == VisMF::Header::NoFabHeaderFAMinMax_v1) {
      BL_ASSERT(hd.m_famin.size() == hd.m_ncomp);
      BL_ASSERT(hd.m_famin.size() == hd.m_famax.size());
      for(auto famin : hd.m_famin) {
        os << famin << ',';
      }
      os << '\n';
      for(auto famax : hd.m_famax) {
        os << famax << ',';
      }
      os << '\n';
    }

    if(hd.m_vers == VisMF::Header::NoFabHeader_v1       ||
       hd.m_vers == VisMF::Header::NoFabHeaderMinMax_v1 ||
       hd.m_vers == VisMF::Header::NoFabHeaderFAMinMax_v1)
    {
      if(FArrayBox::getFormat() == FABio::FAB_NATIVE) {
        os << FPC::NativeRealDescriptor() << '\n';
      } else if(FArrayBox::getFormat() == FABio::FAB_NATIVE_32) {
        os << FPC::Native32RealDescriptor() << '\n';
      } else if(FArrayBox::getFormat() == FABio::FAB_IEEE_32) {
        os << FPC::Ieee32NormalRealDescriptor() << '\n';
      }
    }

    if( ! os.good()) {
        amrex::Error("Write of VisMF::Header failed");
    }

    return os;
}

std::istream&
operator>> (std::istream  &is,
            VisMF::Header &hd)
{
    is >> hd.m_vers;
    BL_ASSERT(hd.m_vers != VisMF::Header::Undefined_v1);

    int how;
    is >> how;
    switch(how) {
      case VisMF::OneFilePerCPU:
        hd.m_how = VisMF::OneFilePerCPU;
      break;
      case VisMF::NFiles:
        hd.m_how = VisMF::NFiles;
      break;
      default:
        amrex::Error("Bad case in VisMF::Header.m_how switch");
    }

    is >> hd.m_ncomp;
    BL_ASSERT(hd.m_ncomp >= 0);

    is >> std::ws;
    if (is.peek() == '(') {
        is >> hd.m_ngrow;
    } else {
        int ng;
        is >> ng;
        hd.m_ngrow = IntVect(AMREX_D_DECL(ng,ng,ng));
    }
    BL_ASSERT(hd.m_ngrow.allGE(0));

    int ba_ndims = hd.m_ba.readFrom(is);
    for (int i = ba_ndims; i < AMREX_SPACEDIM; ++i) {
        hd.m_ngrow[i] = 0;
    }

    is >> hd.m_fod;
    BL_ASSERT(hd.m_ba.size() == hd.m_fod.size());

    if(hd.m_vers == VisMF::Header::Version_v1 ||
       hd.m_vers == VisMF::Header::NoFabHeaderMinMax_v1)
    {
      is >> hd.m_min;
      is >> hd.m_max;
      BL_ASSERT(hd.m_ba.size() == hd.m_min.size());
      BL_ASSERT(hd.m_ba.size() == hd.m_max.size());
    }

    if(hd.m_vers == VisMF::Header::NoFabHeaderFAMinMax_v1) {
      AMREX_ASSERT(hd.m_ncomp >= 0 && hd.m_ncomp < std::numeric_limits<int>::max());
      hd.m_famin.resize(hd.m_ncomp);
      hd.m_famax.resize(hd.m_ncomp);
      for(auto & famin : hd.m_famin) {
        famin = read_header_real(is, "Expected a number followed by ',' when reading hd.m_famin");
      }
      for(auto & famax : hd.m_famax) {
        famax = read_header_real(is, "Expected a number followed by ',' when reading hd.m_famax");
      }
    }
    if(hd.m_vers == VisMF::Header::NoFabHeader_v1       ||
       hd.m_vers == VisMF::Header::NoFabHeaderMinMax_v1 ||
       hd.m_vers == VisMF::Header::NoFabHeaderFAMinMax_v1)
    {
      is >> hd.m_writtenRD;
    }


    if( ! is.good()) {
        amrex::Error("Read of VisMF::Header failed");
    }

    return is;
}

VisMF::FabOnDisk::FabOnDisk (std::string name, Long offset)
    :
    m_name(std::move(name)),
    m_head(offset)
{}

VisMF::FabReadLink::FabReadLink(int ranktoread, int faindex, Long fileoffset,
                                const Box &b)
    :
    rankToRead(ranktoread),
    faIndex(faindex),
    fileOffset(fileoffset),
    box(b)
{ }

int
VisMF::nComp () const
{
    return m_hdr.m_ncomp;
}

int
VisMF::nGrow () const
{
    return m_hdr.m_ngrow[0];
}

IntVect
VisMF::nGrowVect () const
{
    return m_hdr.m_ngrow;
}

int
VisMF::size () const
{
    return static_cast<int>(m_hdr.m_ba.size());
}

const BoxArray&
VisMF::boxArray () const
{
    return m_hdr.m_ba;
}

Real
VisMF::min (int fabIndex, int nc) const
{
    BL_ASSERT(0 <= fabIndex && fabIndex < m_hdr.m_ba.size());
    BL_ASSERT(0 <= nc && nc < m_hdr.m_ncomp);

    if(m_hdr.m_min.empty()) {  // ---- these were not in the header
        return std::numeric_limits<Real>::max();
    }

    return m_hdr.m_min[fabIndex][nc];
}

Real
VisMF::min (int nc) const
{
    BL_ASSERT(0 <= nc && nc < m_hdr.m_ncomp);

    if(m_hdr.m_famin.empty()) {  // ---- these were not in the header
        return std::numeric_limits<Real>::max();
    }

    return m_hdr.m_famin[nc];
}

Real
VisMF::max (int fabIndex, int nc) const
{
    BL_ASSERT(0 <= fabIndex && fabIndex < m_hdr.m_ba.size());
    BL_ASSERT(0 <= nc && nc < m_hdr.m_ncomp);

    if(m_hdr.m_max.empty()) {  // ---- these were not in the header
        return std::numeric_limits<Real>::lowest();
    }

    return m_hdr.m_max[fabIndex][nc];
}

Real
VisMF::max (int nc) const
{
    BL_ASSERT(0 <= nc && nc < m_hdr.m_ncomp);

    if(m_hdr.m_famax.empty()) {  // ---- these were not in the header
        return std::numeric_limits<Real>::lowest();
    }

    return m_hdr.m_famax[nc];
}

const FArrayBox&
VisMF::GetFab (int fabIndex, int compIndex) const
{
    if(m_pa[compIndex][fabIndex] == nullptr) {
        m_pa[compIndex][fabIndex] = VisMF::readFAB(fabIndex, m_fafabname, m_hdr, compIndex);
    }
    return *m_pa[compIndex][fabIndex];
}

void
VisMF::clear (int fabIndex, int compIndex)
{
    delete m_pa[compIndex][fabIndex];
    m_pa[compIndex][fabIndex] = nullptr;
}

Long
VisMF::FileOffset (std::ostream& os)
{
    //
    // Set to the end of the file before doing the tellp().
    // This shouldn't be needed except for a bug we've found
    // on edison.  As long as it doesn't hurt anything we'll
    // go with it for now.  The reason it should be OK is that
    // all our open()s for writing in this file are in append
    // mode.  So tellp() should always be at the file end.
    //
    os.seekp(0, std::ios::end);

    return static_cast<std::streamoff>(os.tellp());
}

FArrayBox*
VisMF::readFAB (int idx, const std::string& mf_name)
{
    return VisMF::readFAB(idx, mf_name, m_hdr, -1);
}

FArrayBox*
VisMF::readFAB (int idx, int icomp)
{
    return VisMF::readFAB(idx, m_fafabname, m_hdr, icomp);
}

std::string
VisMF::BaseName (const std::string& filename)
{
    BL_ASSERT(!filename.empty() && filename.back() != '/');

    if(const char *slash = strrchr(filename.c_str(), '/')) {
        //
        // Got at least one slash -- return the following tail.
        //
        return std::string(slash + 1);
    } else {
        //
        // No leading directory portion to name.
        //
        return filename;
    }
}

std::string
VisMF::DirName (const std::string& filename)
{
    BL_ASSERT(!filename.empty() && filename.back() != '/');

    static const std::string TheNullString;

    const char *str = filename.c_str();

    if(const char *slash = strrchr(str, '/')) {
        //
        // Got at least one slash -- return the dirname including last slash.
        //
        int len = static_cast<int>((slash - str) + 1);

        char *buf = new char[len+1];

        strncpy(buf, str, len);

        buf[len] = 0;   // Stringify

        std::string dirname = buf;

        delete [] buf;

        return dirname;
    } else {
        //
        // No directory name here.
        //
        return TheNullString;
    }
}

VisMF::FabOnDisk
VisMF::Write (const FArrayBox&   fab,
              const std::string& filename,
              std::ostream&      os,
              Long&              bytes)
{
//    BL_PROFILE("VisMF::Write_fab");
    VisMF::FabOnDisk fab_on_disk(filename, VisMF::FileOffset(os));

    fab.writeOn(os);
    //
    // Add in the number of bytes in the FAB including the FAB header.
    //
    bytes += (VisMF::FileOffset(os) - fab_on_disk.m_head);

    return fab_on_disk;
}

//
// This does not build a valid header.
//

VisMF::Header::Header () = default;

//
// The more-or-less complete header only exists at IOProcessor().
//

VisMF::Header::Header (const FabArray<FArrayBox>& mf,
                       VisMF::How how,
                       Version version,
                       bool calcMinMax,
                       MPI_Comm comm)
    :
    m_vers(version),
    m_how(how),
    m_ncomp(mf.nComp()),
    m_ngrow(mf.nGrowVect()),
    m_ba(mf.boxArray()),
    m_fod(m_ba.size())
{
//    BL_PROFILE("VisMF::Header");

    if(version == NoFabHeader_v1) {
      m_min.clear();
      m_max.clear();
      m_famin.clear();
      m_famax.clear();
      return;
    }

    bool run_on_device = Gpu::inLaunchRegion()
        && (mf.arena()->isManaged() || mf.arena()->isDevice());
    amrex::ignore_unused(run_on_device);

    if(version == NoFabHeaderFAMinMax_v1) {
      // ---- calculate FabArray min max values only
      m_min.clear();
      m_max.clear();
      m_famin.resize(m_ncomp,  std::numeric_limits<Real>::max());
      m_famax.resize(m_ncomp, -std::numeric_limits<Real>::max());

#ifdef AMREX_USE_GPU
      if (run_on_device) {
        auto const mm = device_minmax(mf);
        for (int L = 0; L < mf.local_size(); ++L) {
          for(int i(0); i < m_ncomp; ++i) {
            m_famin[i] = std::min(m_famin[i], amrex::get<0>(mm[m_ncomp*L+i]));
            m_famax[i] = std::max(m_famax[i], amrex::get<1>(mm[m_ncomp*L+i]));
          }
        }
      } else
#endif
      {
        for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
          const int idx = mfi.index();
          for(int i(0); i < m_ncomp; ++i) {
              auto mm = mf[mfi].minmax<RunOn::Host>(m_ba[idx],i);
              m_famin[i] = std::min(m_famin[i], mm.first);
              m_famax[i] = std::max(m_famax[i], mm.second);
          }
        }
      }
      ParallelAllReduce::Min(m_famin.dataPtr(), static_cast<int>(m_famin.size()), comm);
      ParallelAllReduce::Max(m_famax.dataPtr(), static_cast<int>(m_famax.size()), comm);

      return;
    }

    if(calcMinMax) {
      CalculateMinMax(mf, ParallelDescriptor::IOProcessorNumber(comm), comm);
    }
}

void
VisMF::Header::CalculateMinMax (const FabArray<FArrayBox>& mf,
                                int procToWrite, MPI_Comm comm)
{
    amrex::ignore_unused(procToWrite,comm);

//    BL_PROFILE("VisMF::CalculateMinMax");

    m_min.resize(m_ba.size());
    m_max.resize(m_ba.size());

    bool run_on_device = Gpu::inLaunchRegion()
        && (mf.arena()->isManaged() || mf.arena()->isDevice());
    amrex::ignore_unused(run_on_device);

    //
    // Calculate m_min and m_max on the CPU owning the fab.
    //
#ifdef AMREX_USE_GPU
    if (run_on_device) {
        auto const mm = device_minmax(mf);
        for (int L = 0; L < mf.local_size(); ++L) {
            const int idx = mf.IndexArray()[L];
            m_min[idx].resize(m_ncomp);
            m_max[idx].resize(m_ncomp);
            for(int j(0); j < m_ncomp; ++j) {
                m_min[idx][j] = amrex::get<0>(mm[m_ncomp*L+j]);
                m_max[idx][j] = amrex::get<1>(mm[m_ncomp*L+j]);
            }
        }
    } else
#endif
    {
        for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
            const int idx = mfi.index();

            m_min[idx].resize(m_ncomp);
            m_max[idx].resize(m_ncomp);

            BL_ASSERT(mf[mfi].box().contains(m_ba[idx]));

            for(int j(0); j < m_ncomp; ++j) {
                auto mm = mf[mfi].minmax<RunOn::Host>(m_ba[idx],j);
                m_min[idx][j] = mm.first;
                m_max[idx][j] = mm.second;
            }
        }
    }

#ifdef BL_USE_MPI
    Vector<int> nmtags(ParallelDescriptor::NProcs(comm), 0);
    Vector<int> offset(ParallelDescriptor::NProcs(comm), 0);

    const Vector<int> &pmap = mf.DistributionMap().ProcessorMap();

    for(int i(0), N = mf.size(); i < N; ++i) {
        ++nmtags[pmap[i]];
    }

    for (auto& x : nmtags) {
        // Each Fab corresponds to 2*m_ncomp Reals.
        x *= 2*m_ncomp;
    }

    for(int i = 1, N = static_cast<int>(offset.size()); i < N; ++i) {
        offset[i] = offset[i-1] + nmtags[i-1];
    }

    Vector<Real> senddata(nmtags[ParallelDescriptor::MyProc(comm)]);

    if(senddata.empty()) {
        //
        // Can't let senddata be empty as senddata.dataPtr() will fail.
        //
        senddata.resize(1);
    }

    int ioffset = 0;

    for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const int idx = mfi.index();
        for(int i(0); i < m_ncomp; ++i) {
            senddata[ioffset+i]         = m_min[idx][i];
            senddata[ioffset+m_ncomp+i] = m_max[idx][i];
        }
        ioffset += 2*m_ncomp;
    }

    BL_ASSERT(ioffset == nmtags[ParallelDescriptor::MyProc(comm)]);

    Vector<Real> recvdata(std::size_t(mf.size())*2*m_ncomp);

    BL_COMM_PROFILE(BLProfiler::Gatherv, recvdata.size() * sizeof(Real),
                    ParallelDescriptor::MyProc(comm), BLProfiler::BeforeCall());

    BL_MPI_REQUIRE( MPI_Gatherv(senddata.dataPtr(),
                                nmtags[ParallelDescriptor::MyProc(comm)],
                                ParallelDescriptor::Mpi_typemap<Real>::type(),
                                recvdata.dataPtr(),
                                nmtags.dataPtr(),
                                offset.dataPtr(),
                                ParallelDescriptor::Mpi_typemap<Real>::type(),
                                procToWrite,
                                comm) );

    BL_COMM_PROFILE(BLProfiler::Gatherv, recvdata.size() * sizeof(Real),
                    ParallelDescriptor::MyProc(comm), BLProfiler::AfterCall());

    if(ParallelDescriptor::MyProc(comm) == procToWrite) {
        for(int i(0), N(mf.size()); i < N; ++i) {
            if(pmap[i] != procToWrite) {
                m_min[i].resize(m_ncomp);
                m_max[i].resize(m_ncomp);
            }
        }

        for(int j(0), N(mf.size()); j < N; ++j) {
            if(pmap[j] != procToWrite) {
                for(int k(0); k < m_ncomp; ++k) {
                    m_min[j][k] = recvdata[offset[pmap[j]]+k];
                    m_max[j][k] = recvdata[offset[pmap[j]]+k+m_ncomp];
                }

                offset[pmap[j]] += 2*m_ncomp;
            }
        }
    }
#endif /*BL_USE_MPI*/

    // ---- calculate fabarray min max values
    m_famin.resize(m_ncomp);
    m_famax.resize(m_ncomp);
    for(int comp(0); comp < m_ncomp; ++comp) {
      m_famin[comp] =  std::numeric_limits<Real>::max();
      m_famax[comp] = -std::numeric_limits<Real>::max();
    }

    for(auto & ibox : m_min) {
      for(int comp(0); comp < ibox.size(); ++comp) {
        m_famin[comp] = std::min(m_famin[comp], ibox[comp]);
      }
    }
    for(auto & ibox : m_max) {
      for(int comp(0); comp < ibox.size(); ++comp) {
        m_famax[comp] = std::max(m_famax[comp], ibox[comp]);
      }
    }
}

Long
VisMF::WriteHeaderDoit (const std::string&mf_name, const VisMF::Header& hdr)
{
    std::string MFHdrFileName(mf_name);

    MFHdrFileName += TheMultiFabHdrFileSuffix;

    VisMF::IO_Buffer io_buffer(ioBufferSize);

    std::ofstream MFHdrFile;

    MFHdrFile.rdbuf()->pubsetbuf(io_buffer.dataPtr(), io_buffer.size());

    MFHdrFile.open(MFHdrFileName.c_str(), std::ios::out | std::ios::trunc);

    if( ! MFHdrFile.good()) {
        amrex::FileOpenFailed(MFHdrFileName);
    }

    MFHdrFile << hdr;

    //
    // Add in the number of bytes written out in the Header.
    //
    Long bytesWritten = VisMF::FileOffset(MFHdrFile);

    MFHdrFile.flush();
    MFHdrFile.close();

    return bytesWritten;
}

Long
VisMF::WriteHeader (const std::string &mf_name, VisMF::Header &hdr,
                    int procToWrite, MPI_Comm comm)
{
//    BL_PROFILE("VisMF::WriteHeader");
    Long bytesWritten(0);

    if(ParallelDescriptor::MyProc(comm) == procToWrite) {

        bytesWritten += WriteHeaderDoit(mf_name, hdr);

        if(checkFilePositions) {
          std::stringstream hss;
          hss << hdr;
          if(static_cast<std::streamoff>(hss.tellp()) != bytesWritten) {
              amrex::ErrorStream() << "**** tellp error: hss.tellp() != bytesWritten :  "
                                   << hss.tellp() << "  " << bytesWritten << '\n';
          }
        }

    }
    return bytesWritten;
}


Long
VisMF::Write (const FabArray<FArrayBox>&    mf,
              const std::string& mf_name,
              VisMF::How         how,
              bool               set_ghost)
{
    BL_PROFILE("VisMF::Write(FabArray)");
    BL_ASSERT(!mf_name.empty() && mf_name.back() != '/');
    BL_ASSERT(currentVersion != VisMF::Header::Undefined_v1);

    // ---- add stream retry
    // ---- add stream buffer (to nfiles)
    auto whichRD = FArrayBox::getDataDescriptor();
    bool doConvert(*whichRD != FPC::NativeRealDescriptor());

#ifdef AMREX_USE_GPU
    // Same as in AsyncWriteDoit: in a no-sync region, wait for GPU work
    // still writing mf unless the reads below are ordered after it.
    if (Gpu::inNoSyncRegion()) {
        const bool data_on_device = mf.arena()->isManaged() || mf.arena()->isDevice();
        if (!data_on_device || !Gpu::inLaunchRegion() || !Gpu::inStreamOrderedRegion()) {
            Gpu::streamSynchronizeAll();
        }
    }
#endif

    if(set_ghost && mf.nGrowVect() != 0) {
        auto* the_mf = const_cast<FabArray<FArrayBox>*>(&mf);

        bool run_on_device = Gpu::inLaunchRegion()
            && (mf.arena()->isManaged() || mf.arena()->isDevice());
        amrex::ignore_unused(run_on_device);

#ifdef AMREX_USE_GPU
        Vector<GpuTuple<Real,Real>> dmm;
        if (run_on_device) { dmm = device_minmax(mf); }
#endif
        for(MFIter mfi(*the_mf); mfi.isValid(); ++mfi) {
            const int idx(mfi.index());

            for(int j(0); j < mf.nComp(); ++j) {
#ifdef AMREX_USE_GPU
                if (run_on_device) {
                    auto const& m = dmm[mf.nComp()*mfi.LocalIndex()+j];
                    const Real val = (amrex::get<0>(m) + amrex::get<1>(m)) / 2.0_rt;
                    the_mf->get(mfi).setComplement<RunOn::Device>(val, mf.box(idx), j, 1);
                } else
#endif
                {
                    auto mm = mf[mfi].minmax<RunOn::Host>(mf.box(idx),j);
                    const Real val = (mm.first + mm.second) / 2.0_rt;
                    the_mf->get(mfi).setComplement<RunOn::Host>(val, mf.box(idx), j, 1);
                }
            }
        }
    }

    // ---- check if mf has sparse data
    bool useSparseFPP(false);
    const Vector<int> &pmap = mf.DistributionMap().ProcessorMap();
    std::set<int> procsWithData;
    Vector<int> procsWithDataVector;
    for(int i : pmap) {
      procsWithData.insert(i);
    }
    if(allowSparseWrites && (std::ssize(procsWithData) < nOutFiles)) {
      useSparseFPP = true;
//      amrex::Print() << "SSSSSSSS:  in VisMF::Write:  useSparseFPP for:  " << mf_name << '\n';
      for (auto const& x : procsWithData) {
        procsWithDataVector.push_back(x);
      }
    }

    int coordinatorProc(ParallelDescriptor::IOProcessorNumber());
    Long bytesWritten(0);
    bool calcMinMax(false);
    VisMF::Header hdr(mf, how, currentVersion, calcMinMax);

    std::string filePrefix(mf_name + FabFileSuffix);

    NFilesIter nfi(nOutFiles, filePrefix, groupSets, setBuf);

    bool oldHeader(currentVersion == VisMF::Header::Version_v1);

    if(useSparseFPP) {
        nfi.SetSparseFPP(procsWithDataVector);
    } else if(useDynamicSetSelection) {
        nfi.SetDynamic();
    }
    for( ; nfi.ReadyToWrite(); ++nfi) {
        // ---- find the total number of bytes including fab headers if needed
        const FABio &fio = FArrayBox::getFABio();
        int whichRDBytes(whichRD->numBytes()), nFABs(0);
        Long writeDataItems(0), writeDataSize(0);
        for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
            const FArrayBox &fab = mf[mfi];
            if(oldHeader) {
                std::stringstream hss;
                fio.write_header(hss, fab, fab.nComp());
                bytesWritten += static_cast<std::streamoff>(hss.tellp());
            }
            bytesWritten += fab.box().numPts() * mf.nComp() * whichRDBytes;
            ++nFABs;
        }
        char *allFabData(nullptr);
        bool canCombineFABs(false);
        if((nFABs > 1 || doConvert) && VisMF::useSingleWrite) {
            allFabData = new(std::nothrow) char[bytesWritten];
        }    // ---- else { no need to make a copy for one fab }
        if(allFabData == nullptr) {
            canCombineFABs = false;
        } else {
            canCombineFABs = true;
        }

        if(canCombineFABs) {
            Long writePosition(0);
            for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
                std::streamoff hLength = 0;
                const FArrayBox &fab = mf[mfi];
                writeDataItems = fab.box().numPts() * mf.nComp();
                writeDataSize = writeDataItems * whichRDBytes;
                char *afPtr = allFabData + writePosition;
                if(oldHeader) {
                    std::stringstream hss;
                    fio.write_header(hss, fab, fab.nComp());
                    hLength = static_cast<std::streamoff>(hss.tellp());
                    auto const tstr = hss.view();
                    std::memcpy(afPtr, tstr.data(), hLength);  // ---- the fab header
                }
                Real const* fabdata = fab.dataPtr();
#ifdef AMREX_USE_GPU
                std::unique_ptr<FArrayBox> hostfab;
                if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
                    hostfab = std::make_unique<FArrayBox>(fab.box(), fab.nComp(),
                                                          The_Pinned_Arena());
                    Gpu::dtoh_memcpy_async(hostfab->dataPtr(), fab.dataPtr(),
                                           fab.size()*sizeof(Real));
                    Gpu::streamSynchronize();
                    fabdata = hostfab->dataPtr();
                }
#endif
                if(doConvert) {
                    RealDescriptor::convertFromNativeFormat(static_cast<void *> (afPtr + hLength),
                                                            writeDataItems,
                                                            fabdata, *whichRD);
                } else {    // ---- copy from the fab
                    memcpy(afPtr + hLength, fabdata, writeDataSize);
                }
                writePosition += hLength + writeDataSize;
            }
            nfi.Stream().write(allFabData, bytesWritten);
            nfi.Stream().flush();
            delete [] allFabData;
            if (! nfi.Stream().good()) { amrex::Error("VisMF::Write failed"); }

        } else {    // ---- write fabs individually
            for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
                const FArrayBox &fab = mf[mfi];
                writeDataItems = fab.box().numPts() * mf.nComp();
                writeDataSize = writeDataItems * whichRDBytes;
                if(oldHeader) {
                    std::stringstream hss;
                    fio.write_header(hss, fab, fab.nComp());
                    auto const tstr = hss.view();
                    nfi.Stream().write(tstr.data(), static_cast<std::streamsize>(tstr.size()));    // ---- the fab header
                }
                Real const* fabdata = fab.dataPtr();
#ifdef AMREX_USE_GPU
                std::unique_ptr<FArrayBox> hostfab;
                if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
                    hostfab = std::make_unique<FArrayBox>(fab.box(), fab.nComp(),
                                                          The_Pinned_Arena());
                    Gpu::dtoh_memcpy_async(hostfab->dataPtr(), fab.dataPtr(),
                                           fab.size()*sizeof(Real));
                    Gpu::streamSynchronize();
                    fabdata = hostfab->dataPtr();
                }
#endif
                if(doConvert) {
                    char *cDataPtr = new char[writeDataSize];
                    RealDescriptor::convertFromNativeFormat(static_cast<void *> (cDataPtr),
                                                            writeDataItems,
                                                            fabdata, *whichRD);
                    nfi.Stream().write(cDataPtr, writeDataSize);
                    delete [] cDataPtr;
                } else {    // ---- copy from the fab
                    nfi.Stream().write((char *) fabdata, writeDataSize);
                }
            }
            if (!noFlushAfterWrite) {
                nfi.Stream().flush();
            }

            if (! nfi.Stream().good()) { amrex::Error("VisMF::Write failed"); }
        }
    }

    if(nfi.GetDynamic()) {
        coordinatorProc = nfi.CoordinatorProc();
    }

    if(currentVersion == VisMF::Header::Version_v1 ||
       currentVersion == VisMF::Header::NoFabHeaderMinMax_v1)
    {
        hdr.CalculateMinMax(mf, coordinatorProc);
    }

    VisMF::FindOffsets(mf, filePrefix, hdr, currentVersion, nfi,
                       ParallelDescriptor::Communicator());

    bytesWritten += VisMF::WriteHeader(mf_name, hdr, coordinatorProc);

    return bytesWritten;
}


Long
VisMF::WriteOnlyHeader (const FabArray<FArrayBox> & mf,
                        const std::string         & mf_name,
                        VisMF::How                  how)
{
//    BL_PROFILE("VisMF::WriteOnlyHeader(FabArray)");
    BL_ASSERT(!mf_name.empty() && mf_name.back() != '/');
    BL_ASSERT(currentVersion != VisMF::Header::Undefined_v1);


    Long bytesWritten(0);

    // Construct header for empty MultiFab
    bool calcMinMax(false);
    VisMF::Header hdr(mf, how, currentVersion, calcMinMax);

    // We are saving NO data => nComp = 0, nGrow = {0, 0, 0}
    hdr.m_ncomp = 0;
    hdr.m_ngrow = IntVect{AMREX_D_DECL(0, 0, 0)};

    // Keep the min and max arrays consistent with ncomp = 0 so that the header
    // we write here can be read back.
    hdr.m_famin.clear();
    hdr.m_famax.clear();
    hdr.m_min.assign(hdr.m_ba.size(), Vector<Real>{});
    hdr.m_max.assign(hdr.m_ba.size(), Vector<Real>{});

    // FabOnDisk list is uninitialized => initialize it here.  The name must not
    // contain white space because that is how operator>> tokenizes it.
    for(VisMF::FabOnDisk & fod : hdr.m_fod){
        fod.m_name = "NotSaved";
        fod.m_head = -1;
    }

    // Write header on the IOProcessorNumber
    int coordinatorProc(ParallelDescriptor::IOProcessorNumber());
    bytesWritten += VisMF::WriteHeader(mf_name, hdr, coordinatorProc);

    return bytesWritten;
}


void
VisMF::FindOffsets (const FabArray<FArrayBox> &mf,
                    const std::string &filePrefix,
                    VisMF::Header &hdr,
                    VisMF::Header::Version /*whichVersion*/,
                    NFilesIter &nfi, MPI_Comm comm)
{
//    BL_PROFILE("VisMF::FindOffsets");

    const int myProc(ParallelDescriptor::MyProc(comm));
    const int nProcs(ParallelDescriptor::NProcs(comm));
    int coordinatorProc(ParallelDescriptor::IOProcessorNumber(comm));
    if(nfi.GetDynamic()) {
      coordinatorProc = nfi.CoordinatorProc();
    }

    if(FArrayBox::getFormat() == FABio::FAB_ASCII ||
       FArrayBox::getFormat() == FABio::FAB_8BIT)
    {

#ifdef BL_USE_MPI
    Vector<int> nmtags(nProcs,0);
    Vector<int> offset(nProcs,0);

    const Vector<int> &pmap = mf.DistributionMap().ProcessorMap();

    for(int i = 0, N = static_cast<int>(mf.size()); i < N; ++i) {
        ++nmtags[pmap[i]];
    }

    for(int i = 1, N = static_cast<int>(offset.size()); i < N; ++i) {
        offset[i] = offset[i-1] + nmtags[i-1];
    }

    Vector<Long> senddata(nmtags[myProc]);

    if(senddata.empty()) {
      // Can't let senddata be empty as senddata.dataPtr() will fail.
      senddata.resize(1);
    }

    int ioffset(0);

    for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
      senddata[ioffset++] = hdr.m_fod[mfi.index()].m_head;
    }

    BL_ASSERT(ioffset == nmtags[myProc]);

    Vector<Long> recvdata(mf.size());

    BL_COMM_PROFILE(BLProfiler::Gatherv, recvdata.size() * sizeof(Long),
                    myProc, BLProfiler::BeforeCall());

    BL_MPI_REQUIRE( MPI_Gatherv(senddata.dataPtr(),
                                nmtags[myProc],
                                ParallelDescriptor::Mpi_typemap<Long>::type(),
                                recvdata.dataPtr(),
                                nmtags.dataPtr(),
                                offset.dataPtr(),
                                ParallelDescriptor::Mpi_typemap<Long>::type(),
                                coordinatorProc,
                                comm) );

    BL_COMM_PROFILE(BLProfiler::Gatherv, recvdata.size() * sizeof(Long),
                    myProc, BLProfiler::AfterCall());

    if(myProc == coordinatorProc) {
        Vector<int> cnt(nProcs,0);

        for(int j(0), N(mf.size()); j < N; ++j) {
            const int i(pmap[j]);
            hdr.m_fod[j].m_head = recvdata[offset[i]+cnt[i]];

            const std::string name(NFilesIter::FileName(nOutFiles, filePrefix, i, groupSets));

            hdr.m_fod[j].m_name = VisMF::BaseName(name);

            ++cnt[i];
        }
    }
#endif /*BL_USE_MPI*/


    } else {    // ---- calculate offsets

      auto whichRD = FArrayBox::getDataDescriptor();
      const FABio &fio = FArrayBox::getFABio();
      int whichRDBytes(whichRD->numBytes());
      int nComps(mf.nComp());

      if(myProc == coordinatorProc) {   // ---- calculate offsets
        const BoxArray &mfBA = mf.boxArray();
        const DistributionMapping &mfDM = mf.DistributionMap();
        Vector<Long> fabHeaderBytes(mfBA.size(), 0);
        int nFiles(NFilesIter::ActualNFiles(nOutFiles));
        int whichFileNumber(-1);
        std::string whichFileName;
        Vector<Long> currentOffset(nProcs, 0L);

        if(hdr.m_vers == VisMF::Header::Version_v1) {
          // ---- find the length of the fab header instead of asking the file system
          for(int i(0); i < mfBA.size(); ++i) {
            std::stringstream hss;
            FArrayBox tempFab(mf.fabbox(i), nComps, false);  // ---- no alloc
            fio.write_header(hss, tempFab, tempFab.nComp());
            fabHeaderBytes[i] = static_cast<std::streamoff>(hss.tellp());
          }
        }

        std::map<int, Vector<int> > rankBoxOrder;  // ---- [rank, boxarray index array]
        for(int i(0); i < mfBA.size(); ++i) {
          rankBoxOrder[mfDM[i]].push_back(i);
        }

        Vector<int> fileNumbers;
        if(nfi.GetDynamic()) {
          fileNumbers = nfi.FileNumbersWritten();
        }
        else if(nfi.GetSparseFPP()) {        // if sparse, write to (file number = rank)
          fileNumbers.resize(nProcs);
          for(int i(0); i < nProcs; ++i) {
            fileNumbers[i] = i;
          }
        }
        else {
          fileNumbers.resize(nProcs);
          for(int i(0); i < nProcs; ++i) {
            fileNumbers[i] = NFilesIter::FileNumber(nFiles, i, groupSets);
          }
        }

        const Vector< Vector<int> > &fileNumbersWriteOrder = nfi.FileNumbersWriteOrder();

        for(const auto & fn : fileNumbersWriteOrder) {
          for(int rank : fn) {
            auto rboIter = rankBoxOrder.find(rank);

            if(rboIter != rankBoxOrder.end()) {
              Vector<int> &index = rboIter->second;
              whichFileNumber = fileNumbers[rank];
              whichFileName   = VisMF::BaseName(NFilesIter::FileName(whichFileNumber, filePrefix));

              for(int i : index) {
                 hdr.m_fod[i].m_name = whichFileName;
                 hdr.m_fod[i].m_head = currentOffset[whichFileNumber];
                 currentOffset[whichFileNumber] += mf.fabbox(i).numPts() * nComps * whichRDBytes
                                                   + fabHeaderBytes[i];
              }
            }
          }
        }
      }
    }
}


void
VisMF::RemoveFiles(const std::string &mf_name, bool a_verbose)
{
    if(ParallelDescriptor::IOProcessor()) {
      std::string MFHdrFileName(mf_name + TheMultiFabHdrFileSuffix);
      if(a_verbose) {
        amrex::Print() << "---- removing:  " << MFHdrFileName << '\n';
      }
      int retVal(std::remove(MFHdrFileName.c_str()));
      if(a_verbose) {
        if(retVal != 0) {
          amrex::Print() << "---- error removing:  " << MFHdrFileName << "  errno = "
                    << strerror(errno) << '\n';
        }
      }
      for(int ip(0); ip < nOutFiles; ++ip) {
        std::string fileName(NFilesIter::FileName(nOutFiles, mf_name + FabFileSuffix, ip, true));
        if(a_verbose) {
          amrex::Print() << "---- removing:  " << fileName << '\n';
        }
        int rv(std::remove(fileName.c_str()));
        if(a_verbose) {
          if(rv != 0) {
            amrex::Print() << "---- error removing:  " << fileName << "  errno = "
                      << strerror(errno) << '\n';
          }
        }
      }
    }
}


VisMF::VisMF (std::string fafab_name)
    :
    m_fafabname(std::move(fafab_name))
{
    std::string FullHdrFileName(m_fafabname);

    FullHdrFileName += TheMultiFabHdrFileSuffix;

    Vector<char> fileCharPtr;
    ParallelDescriptor::ReadAndBcastFile(FullHdrFileName, fileCharPtr);
    std::string fileCharPtrString(fileCharPtr.dataPtr());
    std::istringstream infs(fileCharPtrString, std::istringstream::in);

    infs >> m_hdr;

    AMREX_ASSERT(m_hdr.m_ncomp >= 0 && m_hdr.m_ncomp < std::numeric_limits<int>::max());
    m_pa.resize(m_hdr.m_ncomp);

    for(auto & vfabptr : m_pa) {
        vfabptr.resize(m_hdr.m_ba.size(), nullptr);
    }
}

FArrayBox*
VisMF::readFAB (int                  idx,
                const std::string   &mf_name,
                const VisMF::Header &hdr,
                int                  whichComp)
{
//    BL_PROFILE("VisMF::readFAB_idx");
    Box fab_box(hdr.m_ba[idx]);
    if(hdr.m_ngrow.max() > 0) {
        fab_box.grow(hdr.m_ngrow);
    }

    auto* fab = new FArrayBox(fab_box, whichComp == -1 ? hdr.m_ncomp : 1);

    std::string FullName(VisMF::DirName(mf_name));
    FullName += hdr.m_fod[idx].m_name;

    std::ifstream *infs = VisMF::OpenStream(FullName);
    infs->seekg(hdr.m_fod[idx].m_head, std::ios::beg);

    if(hdr.m_vers == Header::Version_v1) {
      if(whichComp == -1) {    // ---- read all components
        fab->readFrom(*infs);
      } else {
        fab->readFrom(*infs, whichComp);
      }
    } else {
      Real* fabdata = fab->dataPtr();
#ifdef AMREX_USE_GPU
      std::unique_ptr<FArrayBox> hostfab;
      if (fab->arena()->isManaged() || fab->arena()->isDevice()) {
          hostfab = std::make_unique<FArrayBox>(fab->box(), fab->nComp(), The_Pinned_Arena());
          fabdata = hostfab->dataPtr();
      }
#endif
      if(whichComp == -1) {    // ---- read all components
        if(hdr.m_writtenRD == FPC::NativeRealDescriptor()) {
          infs->read((char *) fabdata, static_cast<std::streamsize>(fab->nBytes()));
        } else {
          Long readDataItems(fab->box().numPts() * fab->nComp());
          RealDescriptor::convertToNativeFormat(fabdata, readDataItems,
                                                *infs, hdr.m_writtenRD);
        }

      } else {
        Long bytesPerComp(fab->box().numPts() * hdr.m_writtenRD.numBytes());
        infs->seekg(bytesPerComp * whichComp, std::ios::cur);
        if(hdr.m_writtenRD == FPC::NativeRealDescriptor()) {
          infs->read((char *) fabdata, bytesPerComp);
        } else {
          Long readDataItems(fab->box().numPts());  // ---- one component only
          RealDescriptor::convertToNativeFormat(fabdata, readDataItems,
                                                *infs, hdr.m_writtenRD);
        }
      }
#ifdef AMREX_USE_GPU
      if (hostfab) {
          Gpu::htod_memcpy_async(fab->dataPtr(), hostfab->dataPtr(), fab->size()*sizeof(Real));
          Gpu::streamSynchronize();
      }
#endif
    }

    if (!(infs->good())) { amrex::Error("VisMF::readFAB failed"); }

    VisMF::CloseStream(FullName);

    return fab;
}


void
VisMF::readFAB (FabArray<FArrayBox> &mf,
                int                  idx,
                const std::string&   mf_name,
                const VisMF::Header& hdr)
{
//    BL_PROFILE("VisMF::readFAB_mf");
    FArrayBox &fab = mf[idx];

    std::string FullName(VisMF::DirName(mf_name));
    FullName += hdr.m_fod[idx].m_name;

    std::ifstream *infs = VisMF::OpenStream(FullName);
    infs->seekg(hdr.m_fod[idx].m_head, std::ios::beg);

    Box box = fab.box();
    if (hdr.m_ngrow != mf.nGrowVect()) {
        box.grow(hdr.m_ngrow - mf.nGrowVect());
    }
    std::unique_ptr<FArrayBox> hostfab;

    if(NoFabHeader(hdr)) {
      Real* fabdata = fab.dataPtr();
#ifdef AMREX_USE_GPU
      if (fab.arena()->isManaged() || fab.arena()->isDevice() || box != fab.box()) {
          hostfab = std::make_unique<FArrayBox>(box, fab.nComp(), The_Pinned_Arena());
          fabdata = hostfab->dataPtr();
      }
#else
      if (box != fab.box()) {
          hostfab = std::make_unique<FArrayBox>(box, fab.nComp());
          fabdata = hostfab->dataPtr();
      }
#endif

      if(hdr.m_writtenRD == FPC::NativeRealDescriptor()) {
          auto nbytes = hostfab ? hostfab->nBytes() : fab.nBytes();
          infs->read((char *) fabdata, static_cast<std::streamsize>(nbytes));
      } else {
          auto readDataItems = hostfab ? hostfab->size() : fab.size();
          RealDescriptor::convertToNativeFormat(fabdata, readDataItems,
                                                *infs, hdr.m_writtenRD);
      }
#ifdef AMREX_USE_GPU
      if (hostfab) {
          if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
              fab.template copy<RunOn::Device>(*hostfab);
              Gpu::streamSynchronize();
          } else {
              fab.template copy<RunOn::Host>(*hostfab);
          }
      }
#else
      if (hostfab) {
          fab.copy(*hostfab);
      }
#endif
    } else {
        if (box == fab.box()) {
            fab.readFrom(*infs);
        } else {
#ifdef AMREX_USE_GPU
            if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
                hostfab = std::make_unique<FArrayBox>(box, fab.nComp(), The_Pinned_Arena());
                hostfab->readFrom(*infs);
                fab.template copy<RunOn::Device>(*hostfab);
                Gpu::streamSynchronize();
            } else
#endif
            {
                hostfab = std::make_unique<FArrayBox>(box, fab.nComp());
                hostfab->readFrom(*infs);
                fab.template copy<RunOn::Host>(*hostfab);
            }
        }
    }

    if (!(infs->good())) { amrex::Error("VisMF::readFAB failed"); }

    VisMF::CloseStream(FullName);
}


void
VisMF::Read (FabArray<FArrayBox> &mf,
             const std::string   &mf_name,
             const char *faHeader,
             int coordinatorProc,
             int allow_empty_mf)
{
    BL_PROFILE("VisMF::Read()");

    VisMF::Header hdr;
    double hEndTime, hStartTime, faCopyTime(0.0);
    double startTime(amrex::second());
    static double totalTime(0.0);
    int myProc(ParallelDescriptor::MyProc());
    int messTotal(0);

    if(verbose && myProc == coordinatorProc) {
        amrex::AllPrint() << myProc << "::VisMF::Read:  about to read:  " << mf_name << '\n';
    }

    std::string FullHdrFileName(mf_name + TheMultiFabHdrFileSuffix);

    {
        hStartTime = amrex::second();
        std::string fileCharPtrString;
        if(faHeader == nullptr) {
          Vector<char> fileCharPtr;
          ParallelDescriptor::ReadAndBcastFile(FullHdrFileName, fileCharPtr);
          fileCharPtrString = fileCharPtr.dataPtr();
        } else {
          fileCharPtrString = faHeader;
        }
        std::istringstream infs(fileCharPtrString, std::istringstream::in);

        infs >> hdr;

        hEndTime = amrex::second();
    }

    // This allows us to read in an empty MultiFab without an error -- but only if explicitly told to
    if (allow_empty_mf > 0)
    {
        if (hdr.m_ba.empty()) { return; }
    } else {
        if (hdr.m_ba.empty())
        {
            amrex::Print() << "In trying to read " << mf_name << '\n';
            amrex::Error("Empty box array");
        }
    }

    if (mf.empty()) {
        DistributionMapping dm = vismf_make_dm(hdr.m_ba);
        mf.define(hdr.m_ba, dm, hdr.m_ncomp, hdr.m_ngrow, MFInfo(), FArrayBoxFactory());
    } else {
        AMREX_ALWAYS_ASSERT(amrex::match(hdr.m_ba,mf.boxArray()) &&
                            hdr.m_ncomp == mf.nComp());
    }

#ifdef BL_USE_MPI

  // ---- This limits the number of concurrent readers per file.
  int nOpensPerFile(nMFFileInStreams);
  int nProcs(ParallelDescriptor::NProcs());
  bool noFabHeader(NoFabHeader(hdr));

  if(noFabHeader && useSynchronousReads && mf.nGrowVect() == 0 && hdr.m_ngrow == 0) {

    // ---- This code is only for reading in file order
    bool doConvert(hdr.m_writtenRD != FPC::NativeRealDescriptor());

    // ---- Create an ordered map of which processors read which
    // ---- Fabs in each file

    std::map<std::string, Vector<FabReadLink> > FileReadChains;        // ---- [filename, chain]
    std::map<std::string, std::set<int> > readFileRanks;              // ---- [filename, ranks]

    auto nBoxes = static_cast<int>(hdr.m_ba.size());
    for(int i(0); i < nBoxes; ++i) {   // ---- create the map
      int undefined(-1);
      std::string fname(hdr.m_fod[i].m_name);
      FileReadChains[fname].push_back(FabReadLink(undefined, undefined, hdr.m_fod[i].m_head, hdr.m_ba[i]));
    }

    std::map<std::string, Vector<FabReadLink> >::iterator frcIter;

    int indexFileOrder(0);
    int currentRank(0);
    FabArray<FArrayBox> fafabFileOrder;
    BoxArray baFileOrder(hdr.m_ba.size());

    Vector<int> ranksFileOrder(mf.DistributionMap().size(), -1);

    Vector<int> nRanksPerFile(FileReadChains.size());
    NItemsPerBin(nProcs, nRanksPerFile);
    // There may be more files than ranks (e.g., restarting on fewer ranks than
    // the run that wrote the data used).  Every file still needs a reader.
    for(int & nrpf : nRanksPerFile) {
      nrpf = std::max(nrpf, 1);
    }
    int currentFileIndex(0);

    for(frcIter = FileReadChains.begin(); frcIter != FileReadChains.end(); ++frcIter) {
      const std::string &fileName = frcIter->first;
      Vector<FabReadLink> &frc = frcIter->second;
      // ---- sort by offset
      std::ranges::sort(frc, [] (const FabReadLink &a, const FabReadLink &b)
                                              { return a.fileOffset < b.fileOffset; } );

      Vector<int> nBoxesPerRank(nRanksPerFile[currentFileIndex]);
      NItemsPerBin(static_cast<int>(frc.size()), nBoxesPerRank);
      int frcIndex(0);

      for(int nbpr : nBoxesPerRank) {
        for(int nb(0); nb < nbpr; ++nb) {

          baFileOrder.set(indexFileOrder, frc[frcIndex].box);
          ranksFileOrder[indexFileOrder] = currentRank;
          frc[frcIndex].rankToRead = currentRank;
          frc[frcIndex].faIndex    = indexFileOrder;
          readFileRanks[fileName].insert(currentRank);

          ++frcIndex;
          ++indexFileOrder;
        }
        ++currentRank;
        currentRank = currentRank % nProcs;
      }
      ++currentFileIndex;
    }

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(indexFileOrder == nBoxes,
                                     "VisMF::Read: not all boxes are assigned a reader");

    DistributionMapping dmFileOrder(std::move(ranksFileOrder));

    bool inFileOrder(mf.DistributionMap() == dmFileOrder && mf.boxArray() == baFileOrder);
    if(inFileOrder) {
      if(myProc == coordinatorProc && verbose) {
          amrex::AllPrint() << "VisMF::Read:  inFileOrder" << '\n';
      }
    } else {
      if(myProc == coordinatorProc && verbose) {
          amrex::AllPrint() << "VisMF::Read:  not inFileOrder" << '\n';
      }
      // ---- make a temporary fabarray in file order
      fafabFileOrder.define(baFileOrder, dmFileOrder, hdr.m_ncomp, hdr.m_ngrow,
                            MFInfo().SetArena(The_Async_Arena()), mf.Factory());
    }

    FabArray<FArrayBox> &whichFA = inFileOrder ? mf : fafabFileOrder;

    // ---- check that a rank only needs to read one file
    std::map<std::string, std::set<int> >::iterator rfrIter;
    std::set<int>::iterator setIter;

    for(rfrIter = readFileRanks.begin(); rfrIter != readFileRanks.end(); ++rfrIter) {
      std::set<int> &rfrSplitSet = rfrIter->second;
      if(rfrSplitSet.empty()) {
        continue;
      }
      // ---- split the set into nstreams sets
      int ssSize = static_cast<int>(rfrSplitSet.size());
      int nStreams(std::min(ssSize, nOpensPerFile));
      int ranksPerStream(ssSize / nStreams); // ---- plus some remainder...
      Vector<std::set<int> > streamSets(nStreams);
      int sIndex(0), sCount(0);
      for(setIter = rfrSplitSet.begin(); setIter != rfrSplitSet.end(); ++setIter) {
        streamSets[sIndex].insert(*setIter);
        if(++sCount >= ranksPerStream) {
          sCount = 0;
          ++sIndex;
          sIndex = std::min(sIndex, static_cast<int>(streamSets.size() - 1));
        }
      }

      for(auto & rfrSet : streamSets) {
        Vector<int> readRanks;
        for(setIter = rfrSet.begin(); setIter != rfrSet.end(); ++setIter) {
          readRanks.push_back(*setIter);
        }

        // ---- all ranks must draw the tag here, not just the readers, so that
        // ---- the tag matches and the tag sequence stays in sync across ranks
        const int readChainTag = ParallelDescriptor::SeqNum();

        if(rfrSet.contains(myProc)) {  // ---- myProc needs to read this file
          const std::string &fileName = rfrIter->first;
          std::string fullFileName(VisMF::DirName(mf_name) + fileName);
          frcIter = FileReadChains.find(fileName);
          BL_ASSERT(frcIter != FileReadChains.end());
          Vector<FabReadLink> &frc = frcIter->second;
          for(NFilesIter nfi(std::move(fullFileName), std::move(readRanks), false, readChainTag);
              nfi.ReadyToRead(); ++nfi) {

              // ---- confirm the data is contiguous in the stream
              Long firstOffset(-1);
              for(auto & i : frc) {
                if(myProc == i.rankToRead) {
                  firstOffset = i.fileOffset;
                  break;
                }
              }

              bool dataIsContiguous(true);
              Long currentOffset(firstOffset), bytesToRead(0);
              int nFABs(0);

              for(auto & i : frc) {
                if(myProc == i.rankToRead) {
                  if(currentOffset != i.fileOffset) {
                    dataIsContiguous = false;
                  } else {
                    FArrayBox &fab = whichFA[i.faIndex];
                    Long fabBytesToRead(fab.box().numPts() * fab.nComp() * hdr.m_writtenRD.numBytes());
                    currentOffset += fabBytesToRead;
                    bytesToRead   += fabBytesToRead;
                    ++nFABs;
                  }
                }
              }
              AMREX_ASSERT(bytesToRead >= 0 && bytesToRead < std::numeric_limits<Long>::max());
              char *allFabData;
              bool canCombineFABs(false);
              if(nFABs > 1 && dataIsContiguous && VisMF::useSingleRead) {
                allFabData = new(std::nothrow) char[bytesToRead];
                if(allFabData == nullptr) {
                  canCombineFABs = false;
                } else {
                  canCombineFABs = true;
                }
              }
              if(canCombineFABs) {
                nfi.Stream().seekp(firstOffset, std::ios::beg);
                nfi.Stream().read(allFabData, bytesToRead);

                currentOffset = 0;  // ---- this is now relative to allFabData

                for(auto & i : frc) {
                  if(myProc == i.rankToRead) {
                    char *afPtr = allFabData + currentOffset;
                    FArrayBox &fab = whichFA[i.faIndex];
                    Real* fabdata = fab.dataPtr();
#ifdef AMREX_USE_GPU
                    std::unique_ptr<FArrayBox> hostfab;
                    if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
                        hostfab = std::make_unique<FArrayBox>(fab.box(), fab.nComp(),
                                                              The_Pinned_Arena());
                        fabdata = hostfab->dataPtr();
                    }
#endif
                    Long readDataItems(fab.box().numPts() * fab.nComp());
                    AMREX_ASSERT(readDataItems >= 0 && readDataItems < std::numeric_limits<Long>::max());
                    if(doConvert) {
                      RealDescriptor::convertToNativeFormat(fabdata, readDataItems,
                                                            afPtr, hdr.m_writtenRD);
                    } else {
                      auto nbytes = fab.nBytes();
                      AMREX_ASSERT(bytesToRead > currentOffset && std::cmp_less_equal(nbytes, (bytesToRead - currentOffset)));
                      std::memcpy(fabdata, afPtr, nbytes);
                    }
                    currentOffset += readDataItems * hdr.m_writtenRD.numBytes();
#ifdef AMREX_USE_GPU
                    if (hostfab) {
                        Gpu::htod_memcpy_async(fab.dataPtr(), hostfab->dataPtr(),
                                               fab.size()*sizeof(Real));
                        Gpu::streamSynchronize();
                    }
#endif
                  }
                }
                delete [] allFabData;

              } else {          // ---- cannot use one read
                for(auto & i : frc) {
                  if(myProc == i.rankToRead) {
                    if(static_cast<std::streamoff>(nfi.SeekPos()) != i.fileOffset) {
                      nfi.Stream().seekp(i.fileOffset, std::ios::beg);
                    }
                    FArrayBox &fab = whichFA[i.faIndex];
                    Real* fabdata = fab.dataPtr();
#ifdef AMREX_USE_GPU
                    std::unique_ptr<FArrayBox> hostfab;
                    if (fab.arena()->isManaged() || fab.arena()->isDevice()) {
                        hostfab = std::make_unique<FArrayBox>(fab.box(), fab.nComp(),
                                                              The_Pinned_Arena());
                        fabdata = hostfab->dataPtr();
                    }
#endif
                    if(doConvert) {
                      Long readDataItems(fab.box().numPts() * fab.nComp());
                      AMREX_ASSERT(readDataItems >= 0 && readDataItems < std::numeric_limits<Long>::max());
                      RealDescriptor::convertToNativeFormat(fabdata, readDataItems,
                                                            nfi.Stream(), hdr.m_writtenRD);
                    } else {
                      auto nbytes = static_cast<std::streamsize>(fab.nBytes());
                      AMREX_ASSERT(nbytes >= 0 && nbytes < std::numeric_limits<std::streamsize>::max());
                      nfi.Stream().read((char *) fabdata, nbytes);
                    }
#ifdef AMREX_USE_GPU
                    if (hostfab) {
                        Gpu::htod_memcpy_async(fab.dataPtr(), hostfab->dataPtr(),
                                               fab.size()*sizeof(Real));
                        Gpu::streamSynchronize();
                    }
#endif
                  }
                }
              }

              if (! nfi.Stream().good()) { amrex::Error("VisMF::Read failed"); }

          }    // ---- end NFilesIter
        }

      }
    }

    if( ! inFileOrder) {
      faCopyTime = amrex::second();
      mf.ParallelCopy(fafabFileOrder);
      faCopyTime = amrex::second() - faCopyTime;
    }

  } else {    // ---- (noFabHeader && useSynchronousReads) == false

    int nReqs(0), ioProcNum(coordinatorProc);
    int nBoxes = static_cast<int>(hdr.m_ba.size());
    int totalIOReqs(nBoxes), nFiles(-1);
    std::vector<int> iDone(2);
    const int iDoneIndex(0), iDoneCount(1);
    std::set<int> busyProcs;  // [whichProc]
    std::map<std::string, int> fileNames;  // <filename, allreadsindex>
    std::multiset<int> availableFiles;  // [whichFile]  supports multiple reads/file
    int allReadsIndex(0);
    ParallelDescriptor::Message rmess;
    Vector<std::map<int,std::map<Long,int> > > allReads; // [file]<proc,<seek,index>>


    for(int i(0); i < nBoxes; ++i) {   // count the files
      int whichProc(mf.DistributionMap()[i]);
      if(whichProc == myProc) {
        ++nReqs;
      }
      if(myProc == coordinatorProc) {
        std::string fname(hdr.m_fod[i].m_name);
        if(fileNames.insert(std::pair<std::string,int>(fname,allReadsIndex)).second)
        {
          ++allReadsIndex;
        }
      }
    }

    if(myProc == coordinatorProc) {    // fill availableFiles
      nFiles = static_cast<int>(fileNames.size());
      for(int i(0); i < nFiles; ++i) {
        for(int nOpens(0); nOpens < nOpensPerFile; ++nOpens) {
          availableFiles.insert(i);
        }
      }
      allReads.resize(nFiles);
      int whichProc;
      Long iSeekPos;
      std::map<std::string, int>::iterator fileNamesIter;
      for(int i(0); i < nBoxes; ++i) {   // fill allReads maps
        whichProc = mf.DistributionMap()[i];
        iSeekPos = hdr.m_fod[i].m_head;
        std::string fname(hdr.m_fod[i].m_name);
        fileNamesIter = fileNames.find(fname);
        if(fileNamesIter != fileNames.end()) {
          int findex = fileNamesIter->second;
          allReads[findex][whichProc].insert(std::pair<Long, int>(iSeekPos, i));
        } else {
            amrex::ErrorStream() << "**** Error:  filename not found = " << fname << '\n';
            amrex::Abort("**** Error in VisMF::Read");
        }
      }
    }

    int readTag(ParallelDescriptor::SeqNum());
    int doneTag(ParallelDescriptor::SeqNum());

    if(myProc == coordinatorProc) {  // manage the file locks
      int reqsPending(0), iopFileIndex(0);
      std::deque<int> iopReads;
      MPI_Status status;
      int doneFlag;
      while(totalIOReqs > 0) {
        std::vector<int> vReads;
        std::multiset<int>::iterator aFilesIter;
        aFilesIter = availableFiles.begin();
        while(aFilesIter != availableFiles.end()) {  // handle available files
          int arIndex(*aFilesIter);
          if(allReads[arIndex].empty()) {
            availableFiles.erase(arIndex);
            aFilesIter = availableFiles.begin();
            continue;
          }
          std::map<int,std::map<Long,int> >::iterator whichRead;
          for(whichRead = allReads[arIndex].begin();
              whichRead != allReads[arIndex].end(); ++whichRead)
          {
            int tryProc(whichRead->first);
            if(!busyProcs.contains(tryProc)) {  // tryProc not busy
              busyProcs.insert(tryProc);
              int nReads= static_cast<int>(whichRead->second.size());
              int ir(0);
              vReads.resize(nReads);
              std::map<Long,int>::iterator imiter;
              for(imiter = whichRead->second.begin();
                  imiter != whichRead->second.end(); ++imiter)
              {
                vReads[ir] = imiter->second;  // the mfindex
                ++ir;
              }
              if(tryProc == ioProcNum) {
                iopFileIndex = arIndex;
                for(int irr(0); irr < nReads; ++irr) {
                  iopReads.push_back(vReads[irr]);
                }
              } else {
                ParallelDescriptor::Send(vReads, tryProc, readTag);
                ++messTotal;
                ++reqsPending;
              }
              availableFiles.erase(aFilesIter);
              aFilesIter = availableFiles.begin();
              break;
            }
          }
          if(whichRead == allReads[arIndex].end()) {
            ++aFilesIter;
          } else {
            allReads[arIndex].erase(whichRead);
          }
        }  // end while(aFilesIter...)

        while( ! iopReads.empty()) {
          int index(iopReads.front());
          VisMF::readFAB(mf,index, mf_name, hdr);
          --totalIOReqs;
          iopReads.pop_front();
          if(iopReads.empty()) {
            availableFiles.insert(iopFileIndex);
            busyProcs.erase(ioProcNum);
          }
          ParallelDescriptor::IProbe(MPI_ANY_SOURCE, doneTag, doneFlag, status);
          if(doneFlag) {
            break;
          }
        }

        if(reqsPending > 0) {
          rmess = ParallelDescriptor::Recv(iDone, MPI_ANY_SOURCE, doneTag);

          int index(iDone[iDoneIndex]);
          int procDone(rmess.pid());
          totalIOReqs -= iDone[iDoneCount];
          --reqsPending;
          busyProcs.erase(procDone);
          std::string fname(hdr.m_fod[index].m_name);
          auto fit = fileNames.find(fname);
          if (fit != fileNames.end()) {
            int fileIndex = fit->second;
            availableFiles.insert(fileIndex);
          } else {
            amrex::ErrorStream() << "**** Error:  filename not found = " << fname << '\n';
            amrex::Abort("**** Error in VisMF::Read");
          }
        }

      }  // end while(totalIOReqs...)

    } else {  /// all other procs
      std::vector<int> recReads(nReqs, -1);
      while(nReqs > 0) {
        rmess = ParallelDescriptor::Recv(recReads, ioProcNum, readTag);
        for(std::size_t ir = 0; ir < rmess.count(); ++ir) {
          int mfIndex(recReads[ir]);
          VisMF::readFAB(mf,mfIndex, mf_name, hdr);
        }
        nReqs -= static_cast<int>(rmess.count());
        iDone[iDoneIndex] = recReads[0];
        iDone[iDoneCount] = static_cast<int>(rmess.count());
        ParallelDescriptor::Send(iDone, ioProcNum, doneTag);
      }
    }

  }

#else
    for(MFIter mfi(mf); mfi.isValid(); ++mfi) {
      VisMF::readFAB(mf,mfi.index(), mf_name, hdr);
    }
#endif

    if(VisMF::GetUsePersistentIFStreams()) {
      for(auto & idx : hdr.m_fod) {
        std::string FullName(VisMF::DirName(mf_name));
        FullName += idx.m_name;
        VisMF::DeleteStream(FullName);
      }
    }

    if(myProc == coordinatorProc && verbose) {
      auto mfReadTime = amrex::second() - startTime;
      totalTime += mfReadTime;
      amrex::AllPrint() << "FARead ::  nBoxes = " << hdr.m_ba.size()
                        << "  nMessages = " << messTotal << '\n'
                        << "FARead ::  hTime = " << (hEndTime - hStartTime) << '\n'
                        << "FARead ::  faCopyTime = " << faCopyTime << '\n'
                        << "FARead ::  mfReadTime = " << mfReadTime
                        << "  totalTime = " << totalTime << '\n';
    }

    BL_ASSERT(mf.ok());
}


bool
VisMF::Exist (const std::string& mf_name)
{
    std::string FullHdrFileName(mf_name + TheMultiFabHdrFileSuffix);
    int exist = 0;
    if (ParallelDescriptor::IOProcessor()) {
        std::ifstream iss;
        iss.open(FullHdrFileName.c_str(), std::ios::in);
        exist = iss.good();
    }
    ParallelDescriptor::Bcast(&exist, 1, ParallelDescriptor::IOProcessorNumber());
    return exist;
}

void
VisMF::ReadFAHeader (const std::string &fafabName,
                     Vector<char> &faHeader)
{
//    BL_PROFILE("VisMF::ReadFAHeader()");

    std::string FullHdrFileName(fafabName + TheMultiFabHdrFileSuffix);
    ParallelDescriptor::ReadAndBcastFile(FullHdrFileName, faHeader);
}


bool
VisMF::Check (const std::string& mf_name)
{
//  BL_PROFILE("VisMF::Check()");

  int isOk(true);  // ---- int to broadcast
  int v1(true);

  if(ParallelDescriptor::IOProcessor()) {
   if (verbose) {
       amrex::Print() << "---------------- VisMF::Check:  about to check:  " << mf_name << '\n';
   }

    char c;
    int nBadFabs(0);
    VisMF::Header hdr;
    std::string FullHdrFileName(mf_name);
    FullHdrFileName += TheMultiFabHdrFileSuffix;

    {
        std::ifstream ifs(FullHdrFileName.c_str());
        ifs >> hdr;
        ifs.close();
    }

    if (verbose) {
        amrex::Print() << "hdr.version =  " << hdr.m_vers << "\n"
                       << "hdr.boxarray size =  " << hdr.m_ba.size() << "\n"
                       << "mf.ncomp =  " << hdr.m_ncomp << "\n"
                       << "number of fabs on disk =  " << hdr.m_fod.size() << "\n"
                       << "DirName = " << DirName(mf_name) << "\n"
                       << "mf_name = " << mf_name << "\n"
                       << "FullHdrFileName = " << FullHdrFileName << "\n";
    }

    if(hdr.m_vers != VisMF::Header::Version_v1) {
     v1 = false;
     if (verbose) {
         amrex::Print() << "**** VisMF::Check currently only supports Version_v1." << '\n';
     }
    } else {

    // check that the string FAB is where it should be
    for(int i(0); i < hdr.m_fod.size(); ++i) {
      bool badFab(false);
      FabOnDisk &fod = hdr.m_fod[i];
      std::string FullName(VisMF::DirName(mf_name));
      FullName += fod.m_name;
      std::ifstream ifs;
      ifs.open(FullName.c_str(), std::ios::in|std::ios::binary);

      if( ! ifs.good()) {
          if (verbose) {
              amrex::AllPrint() << "**** Error:  could not open file:  " << FullName << '\n';
          }
          continue;
      }

      ifs.seekg(fod.m_head, std::ios::beg);

      ifs >> c;
      if(c != 'F') {
        badFab = true;
      }
      ifs >> c;
      if(c != 'A') {
        badFab = true;
      }
      ifs >> c;
      if(c != 'B') {
        badFab = true;
      }
      if(badFab) {
        ++nBadFabs;
        if (verbose) {
            amrex::AllPrint() << "**** Error in file:  " << FullName << "  Bad Fab at index = "
                              << i << "  seekpos = " << fod.m_head << "  box = " << hdr.m_ba[i]
                              << '\n';
        }
      }
      ifs.close();

    }
    if(nBadFabs) {
        if (verbose) {
            amrex::AllPrint() << "Total Bad Fabs = " << nBadFabs << '\n';
        }
        isOk = false;
    } else {
        if (verbose) {
            amrex::AllPrint() << "No Bad Fabs." << '\n';
        }
        isOk = true;
    }
    }

  }
  ParallelDescriptor::Bcast(&isOk, 1, ParallelDescriptor::IOProcessorNumber());
  ParallelDescriptor::Bcast(&v1,  1, ParallelDescriptor::IOProcessorNumber());

  return isOk;

}


void
VisMF::clear (int fabIndex)
{
    for(int ncomp = 0, N = static_cast<int>(m_pa.size()); ncomp < N; ++ncomp) {
        clear(fabIndex, ncomp);
    }
}

void
VisMF::clear ()
{
    for(int ncomp = 0, N = static_cast<int>(m_pa.size()); ncomp < N; ++ncomp) {
        for(int fabIndex = 0, M = static_cast<int>(m_pa[ncomp].size()); fabIndex < M; ++fabIndex) {
            clear(fabIndex, ncomp);
        }
    }
}


bool VisMF::NoFabHeader(const VisMF::Header &hdr) {
  if(hdr.m_vers == VisMF::Header::NoFabHeader_v1       ||
    hdr.m_vers == VisMF::Header::NoFabHeaderMinMax_v1 ||
    hdr.m_vers == VisMF::Header::NoFabHeaderFAMinMax_v1)
  {
    return true;
  }
  return false;
}


VisMF::PersistentIFStream::~PersistentIFStream()
{
  if(isOpen) {
    pstr->close();
    delete pstr;
    pstr = nullptr;
    isOpen = false;
  }
}


std::ifstream *VisMF::OpenStream(const std::string &fileName) {
  VisMF::PersistentIFStream &pifs = VisMF::persistentIFStreams[fileName];
  if( ! pifs.isOpen) {
    pifs.pstr = new std::ifstream;
    if(setBuf) {
      pifs.ioBuffer.resize(ioBufferSize);
      pifs.pstr->rdbuf()->pubsetbuf(pifs.ioBuffer.dataPtr(), pifs.ioBuffer.size());
    }
    pifs.pstr->open(fileName.c_str(), std::ios::in | std::ios::binary);
    if( ! pifs.pstr->good()) {
      delete pifs.pstr;
      pifs.pstr = nullptr;
      amrex::FileOpenFailed(fileName);
    }
    pifs.isOpen = true;
    pifs.currentPosition = 0;
  }

  return pifs.pstr;
}


void VisMF::CloseStream(const std::string &fileName, bool forceClose)
{
  if(usePersistentIFStreams && ! forceClose) {
    return;
  }

  VisMF::PersistentIFStream &pifs = VisMF::persistentIFStreams[fileName];
  if(pifs.isOpen) {
    pifs.pstr->close();
    delete pifs.pstr;
    pifs.pstr = nullptr;
    pifs.isOpen = false;
  }
  VisMFBuffer::ClearBuffer(pifs.ioBuffer);
}


void VisMF::DeleteStream(const std::string &fileName)
{
  if(usePersistentIFStreams) {
    auto psIter = VisMF::persistentIFStreams.find(fileName);
    if(psIter != VisMF::persistentIFStreams.end()) {
      VisMF::persistentIFStreams.erase(psIter);
    }
  }
}


void VisMF::CloseAllStreams() {
  VisMF::persistentIFStreams.clear();
}


void
VisMF::AsyncWrite (const FabArray<FArrayBox>& mf, const std::string& mf_name, bool valid_cells_only)
{
    if (AsyncOut::UseAsyncOut()) {
        AsyncWriteDoit(mf, mf_name, false, valid_cells_only);
    } else {
        if (valid_cells_only && mf.nGrowVect() != 0) {
            FabArray<FArrayBox> mf_tmp(mf.boxArray(), mf.DistributionMap(), mf.nComp(), 0);
            amrex::Copy(mf_tmp, mf, 0, 0, mf.nComp(), 0);
            Write(mf_tmp, mf_name);
        } else {
            Write(mf, mf_name);
        }
    }
}

void
VisMF::AsyncWrite (FabArray<FArrayBox>&& mf, const std::string& mf_name, bool valid_cells_only) // NOLINT(cppcoreguidelines-rvalue-reference-param-not-moved)
{
    if (AsyncOut::UseAsyncOut()) {
        // Note that we use `true` below to indicate this is rvalue.
        AsyncWriteDoit(mf, mf_name, true, valid_cells_only);
    } else {
        if (valid_cells_only && mf.nGrowVect() != 0) {
            FabArray<FArrayBox> mf_tmp(mf.boxArray(), mf.DistributionMap(), mf.nComp(), 0);
            amrex::Copy(mf_tmp, mf, 0, 0, mf.nComp(), 0);
            Write(mf_tmp, mf_name);
        } else {
            Write(mf, mf_name);
        }
    }
}

void
VisMF::AsyncWriteDoit (const FabArray<FArrayBox>& mf, const std::string& mf_name,
                       bool is_rvalue, bool valid_cells_only)
{
    BL_PROFILE("VisMF::AsyncWrite()");

    AMREX_ASSERT(!mf_name.empty() && mf_name.back() != '/');
    static_assert(sizeof(int64_t) == sizeof(Real)*2 || sizeof(int64_t) == sizeof(Real),
                  "AsyncWrite: unsupported Real size");

    const DistributionMapping& dm = mf.DistributionMap();

    const int myproc = ParallelDescriptor::MyProc();
    const int nprocs = ParallelDescriptor::NProcs();
    const int io_proc = nprocs - 1;

    RealDescriptor const& whichRD = FPC::NativeRealDescriptor();

    auto hdr = std::make_shared<VisMF::Header>(mf, VisMF::NFiles, VisMF::Header::Version_v1, false);
    if (valid_cells_only) { hdr->m_ngrow = IntVect(0); }

    constexpr int sizeof_int64_over_real = sizeof(int64_t) / sizeof(Real);
    const int n_local_fabs = mf.local_size();
    const int n_global_fabs = mf.size();
    const int ncomp = mf.nComp();
    const Long n_fab_reals = 2*ncomp;
    const Long n_fab_int64 = 1;
    const Long n_fab_nums = (n_fab_reals/sizeof_int64_over_real) + n_fab_int64;
    const Long n_local_nums = n_fab_nums * n_local_fabs + 1;
    Vector<int64_t> localdata(n_local_nums);

    bool data_on_device = mf.arena()->isManaged() || mf.arena()->isDevice();
    bool run_on_device = data_on_device && Gpu::inLaunchRegion();
    amrex::ignore_unused(run_on_device);

#ifdef AMREX_USE_GPU
    // In a no-sync region, GPU work queued earlier may still be writing mf.
    // Below, the host reads it (min/max, copies) unless the work runs on the
    // device; and the device copies are ordered after that work only in a
    // Gpu::StreamOrderedRegion.
    if (Gpu::inNoSyncRegion() && (!run_on_device || !Gpu::inStreamOrderedRegion())) {
        Gpu::streamSynchronizeAll();
    }
#endif

    bool strip_ghost = valid_cells_only && mf.nGrowVect() != 0;

    // Note that AsyncWrite always writes in the native format, ignoring fab.format.
    std::shared_ptr<FABio> fabio(new FABio_binary(FPC::NativeRealDescriptor().clone()));

    int64_t total_bytes = 0;
    if (localdata.size() > 1) {
#ifdef AMREX_USE_GPU
        Vector<GpuTuple<Real,Real>> dmm;
        if (run_on_device) { dmm = device_minmax(mf); }
#endif
        char* pld = (char*)(&(localdata[1]));
        for (MFIter mfi(mf); mfi.isValid(); ++mfi)
        {
            std::memcpy(pld, &total_bytes, sizeof(int64_t));
            pld += sizeof(int64_t);

            const FArrayBox& fab = mf[mfi];
            const Box& bx = mfi.validbox();

            std::stringstream hss;
            FArrayBox valid_fab(bx, ncomp, false);
            FArrayBox const& header_fab = (strip_ghost) ? valid_fab : fab;
            fabio->write_header(hss, header_fab, ncomp);
            total_bytes += static_cast<std::streamoff>(hss.tellp());
            total_bytes += header_fab.size() * whichRD.numBytes();

            // compute min and max
            for (int icomp = 0; icomp < ncomp; ++icomp) {
#ifdef AMREX_USE_GPU
                const int m = ncomp*mfi.LocalIndex()+icomp;
                auto mm = (run_on_device) ? std::make_pair(amrex::get<0>(dmm[m]), amrex::get<1>(dmm[m]))
                                          : fab.minmax<RunOn::Host>(bx,icomp);
#else
                auto mm = fab.minmax<RunOn::Host>(bx,icomp);
#endif
                std::memcpy(pld, &(mm.first), sizeof(Real));
                pld += sizeof(Real);
                std::memcpy(pld, &(mm.second), sizeof(Real));
                pld += sizeof(Real);
            }
        }
    }
    localdata[0] = total_bytes;

    auto globaldata = std::make_shared<Vector<int64_t> >();
    if (nprocs == 1) {
        *globaldata = std::move(localdata);
    }
#ifdef BL_USE_MPI
    else {
        const Long n_global_nums = n_fab_nums * n_global_fabs + nprocs;
        Vector<int> rcnt, rdsp;
        if (myproc == io_proc) {
            globaldata->resize(n_global_nums);
            rcnt.resize(nprocs,1);
            rdsp.resize(nprocs,0);
            for (int k = 0; k < n_global_fabs; ++k) {
                int rank = dm[k];
                rcnt[rank] += static_cast<int>(n_fab_nums);
            }
            std::partial_sum(rcnt.begin(), rcnt.end()-1, rdsp.begin()+1);
        } else {
            globaldata->resize(1,0);
            rcnt.resize(1,0);
            rdsp.resize(1,0);
        }
        BL_MPI_REQUIRE(MPI_Gatherv(localdata.data(), localdata.size(), MPI_INT64_T,
                                   globaldata->data(), rcnt.data(), rdsp.data(), MPI_INT64_T,
                                   io_proc, ParallelDescriptor::Communicator()));
    }
#endif

    auto myfabs = std::make_shared<Vector<FArrayBox> >();
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        Box bx = strip_ghost ? mfi.validbox() : mfi.fabbox();
#ifdef AMREX_USE_GPU
        if (data_on_device) {
            myfabs->emplace_back(bx, mf.nComp(), The_Pinned_Arena());
            auto& new_fab = myfabs->back();
            if (strip_ghost) {
                new_fab.copy<RunOn::Device>(mf[mfi], bx);
            } else {
                Gpu::dtoh_memcpy_async(new_fab.dataPtr(), mf[mfi].dataPtr(), new_fab.size()*sizeof(Real));
            }
        } else
#endif
        {
            if (is_rvalue && ! strip_ghost) {
                myfabs->emplace_back(std::move(const_cast<FArrayBox&>(mf[mfi])));
            } else {
                myfabs->emplace_back(bx, mf.nComp(), The_Cpu_Arena());
                auto& new_fab = myfabs->back();
                new_fab.copy<RunOn::Host>(mf[mfi], bx);
            }
        }
    }

    AsyncOut::Submit([=] ()
    {
        if (myproc == io_proc)
        {
            hdr->m_fod.resize(n_global_fabs);
            hdr->m_min.resize(n_global_fabs);
            hdr->m_max.resize(n_global_fabs);
            hdr->m_famin.clear();
            hdr->m_famax.clear();
            hdr->m_famin.resize(ncomp,std::numeric_limits<Real>::max());
            hdr->m_famax.resize(ncomp,std::numeric_limits<Real>::lowest());

            Vector<int64_t> nbytes_on_rank(nprocs,-1L);
            Vector<Vector<int> > gidx(nprocs);
            for (int k = 0; k < n_global_fabs; ++k) {
                int rank = dm[k];
                gidx[rank].push_back(k);
            }

            auto* pgd = (char*)(globaldata->data());
            {
                int rank = 0, lidx = 0;
                for (int j = 0; j < n_global_fabs; ++j)
                {
                    int k = -1;
                    do {
                        if (nbytes_on_rank[rank] < 0) { // First time for this rank
                            std::memcpy(&(nbytes_on_rank[rank]), pgd, sizeof(int64_t));
                            pgd += sizeof(int64_t);
                        }
                        if (lidx < std::ssize(gidx[rank])) {
                            k = gidx[rank][lidx];
                            ++lidx;
                        } else {
                            ++rank;
                            lidx = 0;
                        }
                    } while (k < 0);

                    hdr->m_min[k].resize(ncomp);
                    hdr->m_max[k].resize(ncomp);

                    int64_t nbytes;
                    std::memcpy(&nbytes, pgd, sizeof(int64_t));
                    pgd += sizeof(int64_t);

                    for (int icomp = 0; icomp < ncomp; ++icomp) {
                        Real cmin, cmax;
                        std::memcpy(&cmin, pgd             , sizeof(Real));
                        std::memcpy(&cmax, pgd+sizeof(Real), sizeof(Real));
                        pgd += sizeof(Real)*2;
                        hdr->m_min[k][icomp] = cmin;
                        hdr->m_max[k][icomp] = cmax;
                        hdr->m_famin[icomp] = std::min(hdr->m_famin[icomp],cmin);
                        hdr->m_famax[icomp] = std::max(hdr->m_famax[icomp],cmax);
                    }

                    auto info = AsyncOut::GetWriteInfo(rank);
                    hdr->m_fod[k].m_name = amrex::Concatenate(VisMF::BaseName(mf_name)+FabFileSuffix,
                                                              info.ifile, 5);
                    hdr->m_fod[k].m_head = nbytes;
                }
            }

            Vector<int64_t> offset(nprocs);
            for (int ip = 0; ip < nprocs; ++ip) {
                auto info = AsyncOut::GetWriteInfo(ip);
                if (info.ispot == 0) {
                    offset[ip] = 0;
                } else {
                    offset[ip] = offset[ip-1] + nbytes_on_rank[ip-1];
                }
            }

            for (int k = 0; k < n_global_fabs; ++k) {
                hdr->m_fod[k].m_head += offset[dm[k]];
            }

            VisMF::WriteHeaderDoit(mf_name, *hdr);
        }

        VisMF::IO_Buffer io_buffer(ioBufferSize);

        AsyncOut::Wait();  // Wait for my turn

        auto info = AsyncOut::GetWriteInfo(myproc);
        if (! myfabs->empty()) {
            // The first rank with FABs among those sharing this file truncates it.
            bool first = true;
            if (info.ispot > 0) {
                for (int k = 0; k < n_global_fabs; ++k) {
                    if (dm[k] >= myproc-info.ispot && dm[k] < myproc) {
                        first = false;
                        break;
                    }
                }
            }
            std::string file_name = amrex::Concatenate(mf_name + FabFileSuffix, info.ifile, 5);
            std::ofstream ofs;
            ofs.rdbuf()->pubsetbuf(io_buffer.dataPtr(), io_buffer.size());
            ofs.open(file_name.c_str(), first ? (std::ios::binary | std::ios::trunc)
                                              : (std::ios::binary | std::ios::app));
            if (!ofs.good()) { amrex::FileOpenFailed(file_name); }
            for (auto const& fab : *myfabs) {
                fabio->write_header(ofs, fab, fab.nComp());
                fabio->write(ofs, fab, 0, fab.nComp());
            }
            ofs.flush();
            if (!ofs.good()) { amrex::Error("VisMF::AsyncWriteDoit failed"); }
            ofs.close();
        }

        AsyncOut::Notify();  // Notify others I am done
    });
}

}

#ifndef EXP_PARTICLE_HDF5_H
#define EXP_PARTICLE_HDF5_H

// Help class for writing the EXP phase-space HDF5 schema from a
// phase-space array.  The schema unchanged from the Component update
// and is the same one tested by the hdf5bods and slabics
// implementations.

#include <algorithm>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include <array>
#include <iostream>

#include <highfive/H5DataSet.hpp>
#include <highfive/H5DataSpace.hpp>
#include <highfive/H5File.hpp>
#include <H5Fpublic.h>
#include <H5Zpublic.h>

#include <mpi.h>

namespace EXP
{

  namespace ParticleHDF5
  {

    //! Pack particle records with the requested output origin.
    template <typename Particles>
    inline std::vector<std::array<double, 7>>
    records(const Particles& particles,
            const std::array<double, 3>& position_origin,
            const std::array<double, 3>& velocity_origin)
    {
      std::vector<std::array<double, 7>> result;
      result.reserve(particles.size());
      for (const auto& p : particles)
        result.push_back({p.mass,
                          p.pos[0] + position_origin[0], p.pos[1] + position_origin[1],
                          p.pos[2] + position_origin[2], p.vel[0] + velocity_origin[0],
                          p.vel[1] + velocity_origin[1], p.vel[2] + velocity_origin[2]});
      return result;
    }

    //! Human-readable name for a supported filter ID, or nullptr if
    //! the ID is not supported by ParticleHDF5.  The IDs are HDF5's
    //! own registered filter IDs (H5Zpublic.h and the HDF Group
    //! filter registry), so they are passed to HDF5 unchanged.
    inline const char* filter_name(unsigned filter)
    {
      switch (filter) {
      case H5Z_FILTER_DEFLATE:    return "GZIP (DEFLATE)";                        // 1
      case H5Z_FILTER_SHUFFLE:    return "SHUFFLE only (no compression)";         // 2
      case H5Z_FILTER_FLETCHER32: return "FLETCHER32 (checksum, no compression)"; // 3
      case H5Z_FILTER_SZIP:       return "SZIP";                                  // 4
      case 307:                   return "BZIP2";
      case 32001:                 return "BLOSC";
      case 32004:                 return "LZ4";
      default:                    return nullptr;
      }
    }

    //! Check a filter ID at option-parse time and return the filter
    //! to use.  An ID that ParticleHDF5 does not support, or a filter
    //! that is not available for encoding in this HDF5 library or on
    //! HDF5_PLUGIN_PATH, is replaced by GZIP (1), or by SHUFFLE only
    //! (2) in the unlikely case that this HDF5 has no GZIP.  A warning
    //! is printed to std::cerr when warn is true (pass myid==0).
    inline unsigned check_filter(unsigned filter, bool warn = true)
    {
      auto can_encode = [](unsigned id)
      {
	const auto fid = static_cast<H5Z_filter_t>(id);
	if (H5Zfilter_avail(fid) <= 0) return false;
	unsigned int config = 0;
	if (H5Zget_filter_info(fid, &config) < 0) return false;
	return (config & H5Z_FILTER_CONFIG_ENCODE_ENABLED) != 0;
      };

      const unsigned fallback =
	can_encode(H5Z_FILTER_DEFLATE) ? H5Z_FILTER_DEFLATE : H5Z_FILTER_SHUFFLE;

      const char* name = filter_name(filter);
      if (name == nullptr) {
	if (warn)
	  std::cerr << "**** WARNING: HDF5 filter ID " << filter << " is not supported."
		    << "  Supported IDs are 1 (GZIP), 2 (SHUFFLE only),"
		    << " 3 (FLETCHER32), 4 (SZIP), 307 (BZIP2), 32001 (BLOSC),"
		    << " 32004 (LZ4)." << std::endl
		    << "**** WARNING: using filter " << fallback << " ("
		    << filter_name(fallback) << ") instead." << std::endl;
	return fallback;
      }

      if (can_encode(filter)) return filter;

      if (warn)
	std::cerr << "**** WARNING: HDF5 filter " << filter << " (" << name << ")"
		  << " is not available for encoding in this HDF5 build or on"
		  << " HDF5_PLUGIN_PATH." << std::endl
		  << "**** WARNING: using filter " << fallback << " ("
		  << filter_name(fallback) << ") instead." << std::endl;
      return fallback;
    }

    //! Create a HighFive::DataSetCreateProps object with chunking and
    //! optional filter.  The filter ID is HDF5's registered ID; see
    //! filter_name() for the supported list.
    inline HighFive::DataSetCreateProps properties(hsize_t size, unsigned filter)
    {
      HighFive::DataSetCreateProps props;

      // An empty particle file has zero-length datasets, which cannot
      // be chunked or filtered; store them contiguously
      if (size == 0) return props;

      // Chunk length (in elements, not bytes) is min(size, 262144)
      props.add(HighFive::Chunking({std::min<hsize_t>(size, 262144)}));

      // Byte shuffle helps the general-purpose compressors.  It is
      // skipped for FLETCHER32 (checksum only, no compression), SZIP
      // (which does its own preprocessing) and BLOSC (which shuffles
      // internally).
      if (filter != H5Z_FILTER_FLETCHER32 && filter != H5Z_FILTER_SZIP &&
	  filter != 32001)
	props.add(HighFive::Shuffle());

      // We could use HighFive::Deflate(level) for GZIP, but we want
      // to support other filters as well, so we use the HDF5 C API
      // directly.  Filter IDs are HDF5's registered IDs:
      //
      //     1: GZIP (DEFLATE)       H5Z_FILTER_DEFLATE
      //     2: SHUFFLE only         H5Z_FILTER_SHUFFLE
      //     3: FLETCHER32 checksum  H5Z_FILTER_FLETCHER32
      //     4: SZIP                 H5Z_FILTER_SZIP
      //   307: BZIP2                (plugin)
      // 32001: BLOSC                (plugin)
      // 32004: LZ4                  (plugin)
      //
      // See https://github.com/HDFGroup/hdf5_plugins/blob/master/docs/RegisteredFilterPlugins.md
      //
      hid_t plist = props.getId();
      auto check = [filter](herr_t status)
      {
	if (status < 0)
	  throw std::runtime_error("ParticleHDF5: could not add HDF5 filter " +
				   std::to_string(filter) + " to the dataset properties");
      };
      auto set_filter = [plist, filter, &check](size_t nelmts, const unsigned* values)
      {
	check(H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, nelmts, values));
      };
      switch (filter) {
      case H5Z_FILTER_DEFLATE:
      case 307:
	{
	  const unsigned level = 5;
	  set_filter(1, &level);
	  break;
	}
      case H5Z_FILTER_SHUFFLE:
	break;                        // shuffle (added above) only
      case H5Z_FILTER_FLETCHER32:
	check(H5Pset_fletcher32(plist));
	break;
      case H5Z_FILTER_SZIP:
	// SZIP needs at least pixels_per_block (16) elements per chunk;
	// smaller datasets are stored uncompressed
	if (size < 16) break;
	// Nearest-neighbor coding, 16 pixels per block
	check(H5Pset_szip(plist, H5_SZIP_NN_OPTION_MASK, 16));
	break;
      case 32004:
	{
	  const unsigned options[] = {0};
	  set_filter(1, options);
	  break;
	}
      case 32001:
	{
	  const unsigned options[] = {0, 0, 0, 0, 5, 1, 1};
	  set_filter(7, options);
	  break;
	}
      default:
	throw std::invalid_argument("ParticleHDF5: unsupported HDF5 filter ID");
      }
      return props;
    }

    //! Write a particle phase-space file with optional auxiliary integer and floating-point data.
    template <typename T>
    inline void write(const std::string& filename,
		      const std::vector<T>& m, const std::vector<T>& x,
		      const std::vector<T>& y, const std::vector<T>& z,
		      const std::vector<T>& u, const std::vector<T>& v,
		      const std::vector<T>& w,
		      const std::vector<std::vector<int>>& aux_ints,
		      const std::vector<std::vector<T>>& aux_floats,
		      const std::optional<std::vector<unsigned long>>& index,
		      unsigned filter)
    {
      const auto count = m.size();	// zero writes a valid, empty file
      if (count > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("ParticleHDF5: particle count exceeds the file format limit");
      if (x.size() != count || y.size() != count || z.size() != count ||
	  u.size() != count || v.size() != count || w.size() != count)
	throw std::invalid_argument("ParticleHDF5: inconsistent phase-space vector sizes");
      
      HighFive::File file(filename, HighFive::File::ReadWrite | HighFive::File::Create | HighFive::File::Truncate);

      const int n = static_cast<int>(count);
      file.createAttribute<int>("num_particles", HighFive::DataSpace::From(n)).write(n);

      const int num_aux_ints = static_cast<int>(aux_ints.size());
      const int num_aux_floats = static_cast<int>(aux_floats.size());
      file.createAttribute<int>("num_aux_ints", HighFive::DataSpace::From(num_aux_ints)).write(num_aux_ints);
      file.createAttribute<int>("num_aux_floats", HighFive::DataSpace::From(num_aux_floats)).write(num_aux_floats);

      auto group = file.createGroup("particles");
      auto props = properties(count, filter);
      group.createDataSet("m", m, props); group.createDataSet("x", x, props); group.createDataSet("y", y, props);
      group.createDataSet("z", z, props); group.createDataSet("u", u, props); group.createDataSet("v", v, props);
      group.createDataSet("w", w, props);
      if (index) group.createDataSet("index", *index, props);
      for (size_t j = 0; j < aux_ints.size(); ++j)
	group.createDataSet("aux_int_" + std::to_string(j), aux_ints[j], props);
      for (size_t j = 0; j < aux_floats.size(); ++j)
	group.createDataSet("aux_float_" + std::to_string(j), aux_floats[j], props);
    }

    //! Write a particle phase-space file from a vector of 7-element arrays with optional auxiliary integer and floating-point data.
    template <typename T>
    inline void write(const std::string& filename,
		      const std::vector<std::array<double, 7>>& particles,
		      int num_aux_ints, int num_aux_floats, unsigned filter)
    {
      std::vector<T> m, x, y, z, u, v, w;
      m.reserve(particles.size()); x.reserve(particles.size()); y.reserve(particles.size()); z.reserve(particles.size());
      u.reserve(particles.size()); v.reserve(particles.size()); w.reserve(particles.size());
      for (const auto& p : particles) {
	m.push_back(p[0]); x.push_back(p[1]); y.push_back(p[2]); z.push_back(p[3]);
	u.push_back(p[4]); v.push_back(p[5]); w.push_back(p[6]);
      }
      if (num_aux_ints < 0 || num_aux_floats < 0)
        throw std::invalid_argument("ParticleHDF5: auxiliary field counts must be non-negative");
      std::vector<std::vector<int>> auxi(num_aux_ints, std::vector<int>(particles.size(), 0));
      std::vector<std::vector<T>> auxf(num_aux_floats, std::vector<T>(particles.size(), 0));
      write(filename, m, x, y, z, u, v, w, auxi, auxf, std::nullopt, filter);
    }

    //! Read this rank's portion of an evolved halo body file, in HDF5 or ASCII.
    template <typename Particle>
    inline int read_halo(const std::string& filename, std::vector<Particle>& particles,
                         int rank, int ranks)
    {
      std::string path = filename;
      std::ifstream input(path);
      if (!input) {
        path += ".h5";
        input.clear();
        input.open(path);
      }
      if (!input)
        throw std::runtime_error("cannot open halo body file " + filename + " or " + filename + ".h5");

      const htri_t hdf5 = H5Fis_hdf5(path.c_str());
      if (hdf5 < 0)
        throw std::runtime_error("cannot identify halo body file format: " + path);

      // Rank zero gets the remainder, matching the legacy ASCII partition.
      auto partition = [rank, ranks](int total) {
        const int per_rank = total / ranks;
        const int remainder = total % ranks;
        return std::make_pair(rank == 0 ? 0 : rank*per_rank + remainder,
                              per_rank + (rank == 0 ? remainder : 0));
      };

      int total = 0, ni = 0, nd = 0;
      auto validate_header = [&] {
        if (total < 0 || ni < 0 || nd < 0)
          throw std::runtime_error("invalid halo body file header: " + path);
      };

      if (hdf5 > 0) {
        input.close();
        HighFive::File file(path, HighFive::File::ReadOnly);
        total = file.getAttribute("num_particles").read<int>();
        ni = file.getAttribute("num_aux_ints").read<int>();
        nd = file.getAttribute("num_aux_floats").read<int>();
        validate_header();

        const auto range = partition(total);
        const int start = range.first, count = range.second;
        particles.assign(count, Particle(ni, nd));
        auto group = file.getGroup("particles");

        auto read_column = [&](const std::string& name, auto value, auto assign) {
          using T = decltype(value);
          auto dataset = group.getDataSet(name);
          if (dataset.getDimensions() != std::vector<size_t>{static_cast<size_t>(total)})
            throw std::runtime_error("invalid length for /particles/" + name + " in " + path);
          if (count == 0) return;
          auto column = dataset.select({static_cast<size_t>(start)}, {static_cast<size_t>(count)})
            .template read<std::vector<T>>();
          for (int i=0; i<count; ++i) assign(particles[i], column[i]);
        };

        read_column("m", 0.0, [](Particle& p, double value) { p.mass = value; });
        const std::array<std::string, 3> positions = {"x", "y", "z"};
        const std::array<std::string, 3> velocities = {"u", "v", "w"};
        for (int k=0; k<3; ++k) {
          read_column(positions[k], 0.0, [k](Particle& p, double value) { p.pos[k] = value; });
          read_column(velocities[k], 0.0, [k](Particle& p, double value) { p.vel[k] = value; });
        }
        for (int k=0; k<ni; ++k)
          read_column("aux_int_" + std::to_string(k), 0,
                      [k](Particle& p, int value) { p.iattrib[k] = value; });
        for (int k=0; k<nd; ++k)
          read_column("aux_float_" + std::to_string(k), 0.0,
                      [k](Particle& p, double value) { p.dattrib[k] = value; });
        return total;
      }

      std::string line;
      std::getline(input, line);
      std::istringstream header(line);
      if (!(header >> total >> ni >> nd))
        throw std::runtime_error("invalid ASCII halo body file header: " + path);
      validate_header();

      const auto [start, count] = partition(total);
      particles.clear();
      particles.reserve(count);
      auto read_line = [&] {
        if (!std::getline(input, line))
          throw std::runtime_error("truncated ASCII halo body file: " + path);
      };
      for (int i=0; i<start; ++i) read_line();
      for (int i=0; i<count; ++i) {
        read_line();
        std::istringstream row(line);
        auto& particle = particles.emplace_back(ni, nd);
        row >> particle.mass;
        for (auto& value : particle.pos) row >> value;
        for (auto& value : particle.vel) row >> value;
        for (auto& value : particle.iattrib) row >> value;
        for (auto& value : particle.dattrib) row >> value;
        if (!row)
          throw std::runtime_error("invalid ASCII particle record in " + path);
      }
      return total;
    }

    //! Collect rank-local phase space records and have rank zero write
    //! one file.
    //!
    //! The records are gathered and written one phase-space column at a
    //! time, so rank zero holds at most one column of the full particle
    //! set (8 bytes per particle, plus 4 more for a float32 copy) rather
    //! than all seven (56 bytes per particle).  Ranks with no particles
    //! are fine, and if no rank has any particles a valid, empty file
    //! (num_particles = 0) is written.  If rank zero cannot write the
    //! file, it reports the error and the run is stopped with
    //! MPI_Abort.  MPI must be initialized: EXP IC generators that call
    //! this are always MPI programs.
    inline void gather_and_write(const std::string& filename,
				 const std::vector<std::array<double, 7>>& local,
				 int num_aux_ints, int num_aux_floats,
				 unsigned filter, bool double_precision,
				 MPI_Comm comm = MPI_COMM_WORLD)
    {
      // This is an MPI-only path
      //
      int is_init = 0;
      MPI_Initialized(&is_init);
      if (not is_init)
	throw std::logic_error("ParticleHDF5::gather_and_write: MPI is not initialized");

      if (num_aux_ints < 0 || num_aux_floats < 0)
	throw std::invalid_argument("ParticleHDF5: auxiliary field counts must be non-negative");

      int myid = 0, ranks = 1;
      MPI_Comm_rank(comm, &myid);
      MPI_Comm_size(comm, &ranks);

      // The file schema uses an int for the particle count, so the
      // per-column Gatherv counts and offsets (in doubles) fit in an
      // int as well.
      constexpr unsigned long long max_particles = std::numeric_limits<int>::max();
      const unsigned long long local_size = std::min<unsigned long long>(local.size(), max_particles + 1);
      unsigned long long total = 0;
      MPI_Allreduce(&local_size, &total, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
      if (total > max_particles)
	throw std::overflow_error("ParticleHDF5: particle count exceeds the file format limit");
      // total == 0 falls through and writes a valid, empty file

      const int local_count = static_cast<int>(local_size);
      const size_t count = static_cast<size_t>(total);
      std::vector<int> counts(myid == 0 ? ranks : 0), offsets;
      MPI_Gather(&local_count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);

      if (myid == 0) {
	offsets.resize(ranks);
	int offset = 0;
	for (int i=0; i<ranks; ++i) {
	  offsets[i] = offset;
	  offset += counts[i];
	}
      }

      // Root opens the file and creates the group.  Any failure is
      // remembered and the root keeps taking part in the collectives
      // (without writing) so that the other ranks do not hang.
      std::string error;
      std::optional<HighFive::File> file;
      std::optional<HighFive::Group> group;
      std::optional<HighFive::DataSetCreateProps> props;

      auto attempt = [&](auto&& action) {
	if (myid != 0 || !error.empty()) return;
	try { action(); }
	catch (const std::exception& e) { error = e.what(); }
      };

      attempt([&] {
	file.emplace(filename, HighFive::File::ReadWrite | HighFive::File::Create | HighFive::File::Truncate);
	const int n = static_cast<int>(count);
	file->createAttribute<int>("num_particles", HighFive::DataSpace::From(n)).write(n);
	file->createAttribute<int>("num_aux_ints", HighFive::DataSpace::From(num_aux_ints)).write(num_aux_ints);
	file->createAttribute<int>("num_aux_floats", HighFive::DataSpace::From(num_aux_floats)).write(num_aux_floats);
	group.emplace(file->createGroup("particles"));
	props.emplace(properties(count, filter));
      });

      static constexpr std::array<const char*, 7> names = {"m", "x", "y", "z", "u", "v", "w"};
      std::vector<double> send(local_count), column(myid == 0 ? count : 0);
      for (size_t col = 0; col < names.size(); ++col) {
	for (int i = 0; i < local_count; ++i) send[i] = local[i][col];
	MPI_Gatherv(send.data(), local_count, MPI_DOUBLE, column.data(),
		    counts.data(), offsets.data(), MPI_DOUBLE, 0, comm);

	attempt([&] {
	  if (double_precision)
	    group->createDataSet(names[col], column, *props);
	  else
	    group->createDataSet(names[col], std::vector<float>(column.begin(), column.end()), *props);
	});
      }

      // Release the column buffers before writing the auxiliary fields
      std::vector<double>().swap(column);
      std::vector<double>().swap(send);

      attempt([&] {
	if (num_aux_ints > 0) {
	  std::vector<int> auxi(count, 0);
	  for (int j = 0; j < num_aux_ints; ++j)
	    group->createDataSet("aux_int_" + std::to_string(j), auxi, *props);
	}
	if (num_aux_floats > 0) {
	  if (double_precision) {
	    std::vector<double> auxf(count, 0);
	    for (int j = 0; j < num_aux_floats; ++j)
	      group->createDataSet("aux_float_" + std::to_string(j), auxf, *props);
	  } else {
	    std::vector<float> auxf(count, 0);
	    for (int j = 0; j < num_aux_floats; ++j)
	      group->createDataSet("aux_float_" + std::to_string(j), auxf, *props);
	  }
	}
	file->flush();
      });

      // Close the file on root before reporting the outcome
      group.reset();
      file.reset();

      // Share root's outcome and stop the run if the write failed
      int failed = error.empty() ? 0 : 1;
      MPI_Bcast(&failed, 1, MPI_INT, 0, comm);
      if (failed) {
	if (myid == 0)
	  std::cerr << "**** ParticleHDF5: FAILED to write phase-space file <"
		    << filename << ">: " << error << std::endl
		    << "**** ParticleHDF5: stopping the run" << std::endl;
	MPI_Abort(comm, 1);
      }
    }

  } // namespace ParticleHDF5

} // namespace EXP

#endif

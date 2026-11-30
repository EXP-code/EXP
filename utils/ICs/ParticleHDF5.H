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

    //! Create a HighFive::DataSetCreateProps object with chunking and
    //! optional filter.
    inline HighFive::DataSetCreateProps properties(hsize_t size, unsigned filter)
    {
      if (size == 0) throw std::invalid_argument("ParticleHDF5: cannot write an empty particle file");

      HighFive::DataSetCreateProps props;
      // chunk size is min(size, 256kB) but at least 1kB
      props.add(HighFive::Chunking({std::min<hsize_t>(size, std::min<hsize_t>(262144, std::max<hsize_t>(1024, size)))}));
      if (filter != 4 && filter != 32001) props.add(HighFive::Shuffle());
      
      // We could use HighFive::Deflate(level) for GZIP, but we want
      // to support other filters as well, so we use the HDF5 C API
      // directly.

      // The filter IDs are from HDF5 1.12.0 and later, see
      // https://support.hdfgroup.org/HDF5/doc/Advanced/Filters.html
      //
      // Filter types:
      // 1: GZIP (DEFLATE)
      // 2: SZIP
      // 3: SHUFFLE
      // 4: FLETCHER32
      // 307: BZIP2
      // 32004: LZ4
      // 32001: BLOSC
      //
      // The filter options are specific to each filter type, see the HDF5 documentation for details.
      //
      hid_t plist = props.getId();
      switch (filter) {
      case 1:
      case 307:
	{
	  const unsigned level = 5;
	  H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, 1, &level);
	  break;
	}
      case 2:
	{
	  const unsigned options[] = {141, 16};
	  H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, 2, options);
	  break;
	}
      case 3:
	return props;                 // shuffle only, no compression
      case 4:
	H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, 0, nullptr);
	return props;
      case 32004:
	{
	  const unsigned options[] = {0};
	  H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, 1, options);
	  break;
	}
      case 32001:
	{
	  const unsigned options[] = {0, 0, 0, 0, 5, 1, 1};
	  H5Pset_filter(plist, filter, H5Z_FLAG_OPTIONAL, 7, options);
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
      const auto count = m.size();
      if (count == 0) return;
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

    //! Write a particle phase-space file from an interleaved [m,x,y,z,u,v,w] buffer.
    template <typename T>
    inline void write_interleaved(const std::string& filename,
				  const std::vector<double>& particles,
				  int num_aux_ints, int num_aux_floats,
				  unsigned filter)
    {
      if (particles.empty()) return;
      if (particles.size() % 7 != 0)
	throw std::invalid_argument("ParticleHDF5: interleaved phase-space buffer must have a multiple-of-7 length");
      if (num_aux_ints < 0 || num_aux_floats < 0)
	throw std::invalid_argument("ParticleHDF5: auxiliary field counts must be non-negative");

      const auto count = particles.size() / 7;
      const int n = static_cast<int>(count);

      HighFive::File file(filename, HighFive::File::ReadWrite | HighFive::File::Create | HighFive::File::Truncate);
      file.createAttribute<int>("num_particles", HighFive::DataSpace::From(n)).write(n);
      file.createAttribute<int>("num_aux_ints", HighFive::DataSpace::From(num_aux_ints)).write(num_aux_ints);
      file.createAttribute<int>("num_aux_floats", HighFive::DataSpace::From(num_aux_floats)).write(num_aux_floats);

      auto group = file.createGroup("particles");
      auto props = properties(count, filter);

      static constexpr std::array<const char*, 7> names = {"m", "x", "y", "z", "u", "v", "w"};
      std::vector<T> field(count);
      for (size_t col = 0; col < names.size(); ++col) {
	for (size_t i = 0; i < count; ++i) field[i] = static_cast<T>(particles[7*i + col]);
	group.createDataSet(names[col], field, props);
      }

      std::vector<int> auxi(count, 0);
      for (int j = 0; j < num_aux_ints; ++j)
	group.createDataSet("aux_int_" + std::to_string(j), auxi, props);

      std::vector<T> auxf(count, 0);
      for (int j = 0; j < num_aux_floats; ++j)
	group.createDataSet("aux_float_" + std::to_string(j), auxf, props);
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
        if (total <= 0 || ni < 0 || nd < 0)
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

    //! Collect rank-local phase space records and have rank zero write one file.
    inline void gather_and_write(const std::string& filename,
				 const std::vector<std::array<double, 7>>& local,
				 int num_aux_ints, int num_aux_floats,
				 unsigned filter, bool double_precision,
				 MPI_Comm comm = MPI_COMM_WORLD)
    {
      // Check if MPI is initialized
      //
      int is_init = 0;
      MPI_Initialized(&is_init);

      // Gather the local counts to rank 0 only if MPI is initialized, otherwise just use the local data
      //
      if (is_init) {
        int myid = 0, ranks = 1;
        MPI_Comm_rank(comm, &myid);
        MPI_Comm_size(comm, &ranks);

        // The file schema uses an int for the particle count. Gather in
        // units of whole records so MPI offsets use that same limit.
        constexpr unsigned long long max_particles = std::numeric_limits<int>::max();
        const unsigned long long local_size = std::min<unsigned long long>(local.size(), max_particles + 1);
        unsigned long long total = 0;
        MPI_Allreduce(&local_size, &total, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
        if (total > max_particles)
          throw std::overflow_error("ParticleHDF5: particle count exceeds the file format limit");
        if (total == 0) return;

        const int local_count = static_cast<int>(local_size);
        std::vector<int> counts(myid == 0 ? ranks : 0);
        MPI_Gather(&local_count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);

        std::vector<int> offsets;
        std::vector<double> received;
        if (myid == 0) {
          offsets.resize(ranks);
          int offset = 0;
          for (int i=0; i<ranks; ++i) {
            offsets[i] = offset;
            offset += counts[i];
          }
          received.resize(7 * static_cast<size_t>(total));
        }

        static_assert(sizeof(std::array<double, 7>) == 7 * sizeof(double));
        MPI_Datatype record;
        MPI_Type_contiguous(7, MPI_DOUBLE, &record);
        MPI_Type_commit(&record);
        MPI_Gatherv(local.data(), local_count, record, received.data(),
                    counts.data(), offsets.data(), record, 0, comm);
        MPI_Type_free(&record);

	if (myid != 0) return;

	// Write the gathered data to the HDF5 file
	//
	if (double_precision) write_interleaved<double>(filename, received, num_aux_ints, num_aux_floats, filter);
	else                  write_interleaved<float >(filename, received, num_aux_ints, num_aux_floats, filter);
	
      } else {
	// Write the local/only data to the HDF5 file
	//
	if (double_precision) write<double>(filename, local, num_aux_ints, num_aux_floats, filter);
	else                  write<float >(filename, local, num_aux_ints, num_aux_floats, filter);
      }
    }

  } // namespace ParticleHDF5

} // namespace EXP

#endif

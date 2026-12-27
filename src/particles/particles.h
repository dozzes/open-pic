#pragma once

#include "util/opic_fwd.h"
#include "grid/vector_3d.h"
#include "util/aligned_alloc.h"

#include <iosfwd>
#include <string>
#include <functional>
#include <set>
#include <vector>


struct alignas(64) Particle
{
    // Default constructor
    Particle()
    : r(0.0, 0.0, 0.0),
      v(0.0, 0.0, 0.0),
      ni(0.0),
      group_id(-2), // -2 indicates "unknown" or "unassigned"
      inactive(0)
    {
    }

    // Constructor using explicit coordinates
    Particle(int group_id_,
        double x_, double y_, double z_,
        double v_x_, double v_y_, double v_z_,
        double ni_)
        : r(x_, y_, z_),
        v(v_x_, v_y_, v_z_),
        ni(ni_),
        group_id(group_id_),
        inactive(0)
    {
    }

    // Constructor using DblVector objects
    Particle(int group_id_,
        const DblVector& vec_r,
        const DblVector& vec_v,
        double ni_)
    : r(vec_r),
      v(vec_v),
      ni(ni_),
      group_id(group_id_),
      inactive(0)
    {
    }

    void to_string(std::string& s) const;

    DblVector r;  // particle position
    DblVector v;  // particle velocity
    double    ni; // ions in simulation particle

    int group_id; // particle group ID

    // Set once the particle has left the domain or hit an absorbing cell.
    // Inactive particles are neither moved nor scattered. Kept in the
    // particle itself (padding of the 64-byte slot) so that the parallel
    // push loop marks and reads it without shared containers.
    //   0 - active, 1 - marked inactive in this step, 2 - free slot
    //   (retired by Particles::remove_inactives, reused by Particles::add).
    unsigned char inactive;
};

std::ostream& operator<<(std::ostream& out, const Particle& p);

class Particles
{
    // Contiguous: the particle loops stream through it. (The std::deque of
    // MSVC allocates every element of this size on its own, a cache miss per
    // particle.) Growing it moves the particles: a reference from at() or
    // operator[] does not survive add() or resize().
    typedef std::vector<Particle, AlignedAllocator<Particle, 64>> ParticlesContainer;

public:
    Particles();

    index_t size() const { return data_.size(); }
    void resize(index_t new_size);

    const Particle& operator[](index_t p) const { return data_[p]; }
    Particle& operator[](index_t p) { return data_[p]; }

    const Particle& at(index_t p) const;
    Particle& at(index_t p);

    // Turns the particles marked inactive since the last call into free
    // slots; nothing is moved or erased in the storage. Costs nothing per
    // live particle. Call between parallel loops only. Returns the number
    // retired.
    size_t remove_inactives();

    // Marks the particle as inactive. Called from the parallel loops for the
    // particle owned by the calling thread.
    void remove_later(index_t p);

    bool is_inactive(index_t p) const;

    // for using from Lua
    void set(index_t p, const Particle& part);

    void set(index_t p,
             const std::string& group_name,
             const DblVector& vec_r, const DblVector& vec_v,
             double ni);

    // Both return the index of the new particle: a free slot left by a
    // retired particle if there is one, otherwise a new one at the end.
    index_t add(const Particle& part);

    index_t add(const std::string& group_name,
                const DblVector& vec_r,
                const DblVector& vec_v,
                double ni);

    void erase(index_t p);

    ParticlesContainer::const_iterator begin() const { return data_.begin(); }
    ParticlesContainer::const_iterator end() const { return data_.end(); }

    ParticlesContainer::iterator begin() { return data_.begin(); }
    ParticlesContainer::iterator end() { return data_.end(); }

    void init_ball(index_t from_idx, index_t parts_num,
                   const DblVector& center, double R,
                   const std::string& grp_name,
                   double v_min, double v_max, double ni);

    // number of active (not removed) particles
    index_t active_count() const;
private:
    ParticlesContainer data_;
    std::vector<index_t> free_; // slots of retired particles, for add()
    std::vector<index_t> marked_; // particles with inactive == 1, in any order
};

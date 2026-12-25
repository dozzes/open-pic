#include "particles/particles.h"
#include "particles/particle_groups.h"
#include "particles/marker_particles.h"
#include "core/check_particle.h"
#include "util/utility.h"
#include "io/io_utilities.h"

#include <fmt/core.h>
#include <algorithm>
#include <functional>
#include <iostream>
#include <ostream>
#include <omp.h>

Particles::Particles()
{
}

index_t Particles::size() const
{
    return data_.size();
}

void Particles::resize(index_t new_size)
{
    data_.resize(new_size);
    free_.erase(std::remove_if(free_.begin(), free_.end(),
                               [new_size](index_t p) { return p >= new_size; }),
                free_.end());
}

const Particle& Particles::operator[](index_t p) const
{
    return data_[p];
}

Particle& Particles::operator[](index_t p)
{
    return data_[p];
}

const Particle& Particles::at(index_t p) const
{
    return data_.at(p);
}

Particle& Particles::at(index_t p)
{
    return data_.at(p);
}

void Particles::set(index_t i, const Particle& part)
{
    data_.at(i) = part;
}

void Particles::set(index_t p,
                    const std::string& group_name,
                    const DblVector& vec_r,
                    const DblVector& vec_v,
                    double ni)
{
    Particle& particle = data_.at(p);

    particle.r = vec_r;
    particle.v = vec_v;
    const int id = ParticleGroups::get_id_by_name(group_name);
    particle.group_id = id;
    particle.ni = ni;
}

index_t Particles::add(const Particle& part)
{
    Particle fresh = part;
    fresh.inactive = 0;

    if (!free_.empty())
    {
        const index_t p = free_.back();
        free_.pop_back();
        data_[p] = fresh;
        return p;
    }

    data_.push_back(fresh);
    return data_.size() - 1;
}

index_t Particles::add(const std::string& group_name,
                       const DblVector& vec_r,
                       const DblVector& vec_v,
                       double ni)
{
    const int id = ParticleGroups::get_id_by_name(group_name);
    return add(Particle(id, vec_r, vec_v, ni));
}

void Particles::erase(index_t p)
{
    data_.erase(data_.begin() + p);

    // Indices above p move down by one.
    free_.erase(std::remove(free_.begin(), free_.end(), p), free_.end());
    for (index_t& f : free_)
        if (f > p) --f;

    MarkerParticles markers;
    markers.remove_idx(p);
}

// Marks the particle as inactive. Called from the parallel push loop for the
// particle owned by the calling thread, so no synchronisation is needed.
void Particles::remove_later(index_t p)
{
    data_[p].inactive = 1;
}

bool Particles::is_inactive(index_t p) const
{
    // An index past the end (for instance a stale marker) is no particle.
    return p >= data_.size() || data_[p].inactive != 0;
}

// Inactive particles are not moved: the indices of the other particles stay
// stable during the run (Lua scripts and marker particles refer to them by
// index). Their slots are reused by add(), so a run with inflow does not
// grow without bound. Markers of a retired particle are dropped so that they
// do not follow the particle that later takes the slot.
size_t Particles::remove_inactives()
{
    const size_t first_new = free_.size();
    const index_t n = data_.size();
    for (index_t p = 0; p < n; ++p)
    {
        if (data_[p].inactive == 1)
        {
            data_[p].inactive = 2;
            free_.push_back(p);
        }
    }

    const size_t retired = free_.size() - first_new;
    if (retired != 0)
    {
        MarkerParticles markers;
        markers.forget(std::vector<index_t>(free_.begin() + first_new, free_.end()));

        // Fill the lowest slots first: keeps the live particles compact.
        std::sort(free_.begin(), free_.end(), std::greater<index_t>());
    }
    return retired;
}

index_t Particles::active_count() const
{
    index_t n = 0;
    for (const Particle& p : data_)
        if (!p.inactive) ++n;
    return n;
}

void Particles::init_ball(index_t from_idx, index_t parts_num,
                          const DblVector& center, double R,
                          const std::string& group_name,
                          double v_min, double v_max, double ni)
{
    const index_t curr_size = data_.size();
    const index_t new_size = from_idx + parts_num;

    if (new_size > curr_size)
        data_.resize(new_size);

    const DblVector vec_v_min(v_min, v_min, v_min);
    for (index_t p = from_idx; p != new_size; ++p)
    {
        DblVector r;
        rnd_ball(R, r);

        Particle& part = data_[p];
        part.r = center + r;
        part.v = vec_v_min + v_max*r/R;
        part.ni = ni;
        const int id = ParticleGroups::get_id_by_name(group_name);
        part.group_id = id;
    }

    std::cout << "\nParticles::init_ball(..): cloud particles index range = ["
              << from_idx << "," << new_size << ")"
              << std::endl;
}

void Particle::to_string(std::string& s) const
{
    s = fmt::format(
        "x = {}\n"
        "y = {}\n"
        "z = {}\n"
        "v_x = {}\n"
        "v_y = {}\n"
        "v_z = {}",
        r.x, r.y, r.z,
        v.x, v.y, v.z
    );
}

std::ostream& operator<<(std::ostream& out, const Particle& particle)
{
    return (out << particle.r.x << "\t" << particle.r.y << "\t" << particle.r.z << "\t"
                << particle.v.x << "\t" << particle.v.y << "\t" << particle.v.z << "\t"
                << particle.ni << std::endl);
}

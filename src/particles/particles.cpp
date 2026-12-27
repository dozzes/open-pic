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

void Particles::resize(index_t new_size)
{
    data_.resize(new_size);
    for (std::vector<index_t>* list : { &free_, &marked_ })
        list->erase(std::remove_if(list->begin(), list->end(),
                                   [new_size](index_t p) { return p >= new_size; }),
                    list->end());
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
    if (part.inactive == 1)
        marked_.push_back(i);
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
    for (std::vector<index_t>* list : { &free_, &marked_ })
    {
        list->erase(std::remove(list->begin(), list->end(), p), list->end());
        for (index_t& f : *list)
            if (f > p) --f;
    }

    MarkerParticles markers;
    markers.remove_idx(p);
}

void Particles::remove_later(index_t p)
{
    data_[p].inactive = 1;
    // Few particles leave in a step: one shared list is enough.
    #pragma omp critical(particles_marked)
    marked_.push_back(p);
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
    if (marked_.empty()) return 0;

    // The threads fill the list in any order; sorted, the run repeats.
    std::sort(marked_.begin(), marked_.end());

    // A particle overwritten by set() since it was marked is not retired.
    std::vector<index_t> retired;
    for (index_t p : marked_)
    {
        if (data_[p].inactive != 1) continue;
        data_[p].inactive = 2;
        retired.push_back(p);
    }
    marked_.clear();

    MarkerParticles markers;
    markers.forget(retired);

    // free_ descends, add() takes from its end: the lowest slots are filled
    // first, which keeps the live particles compact.
    const auto old_end = free_.insert(free_.end(), retired.rbegin(), retired.rend());
    std::inplace_merge(free_.begin(), old_end, free_.end(), std::greater<index_t>());
    return retired.size();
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

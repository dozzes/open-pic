#pragma once

#include "util/opic_fwd.h"
#include "config/diagnostics.h"

#include <string>
#include <unordered_map>
#include <vector>
#include <iostream>

class ParticleGroups
{
public:
    static const char* all_particles_name;
    static const int all_particles_id = -1;

    struct ParticleGroup
    {
        ParticleGroup(const std::string& name_, int id_,
            double charge_, double mass_,
            PIC::Diagnostics diag_);

        std::string name;
        int id;
        double charge;
        double mass;
        PIC::Diagnostics diag;
    };

    ParticleGroups() = default;

    bool create_group(const std::string& name, double charge, double mass, PIC::Diagnostics diag);
    void clear();

    static size_t get_groups_count();
    static int get_id_by_name(const std::string& name);
    static ParticleGroup get_group(const std::string& name);
    static ParticleGroup get_group(int id);

    // Hot-path lookup for the particle loops: no copy, no hashing.
    // id must be a valid group id (particles carry only those).
    static const ParticleGroup& group_by_id(int id) { return *get_instance().by_id[id]; }

    static double max_mp();
    static std::vector<std::string> group_names();

    void to_stream(std::ostream& os) const;

private:
    // Using unordered_map for O(1) string lookup
    typedef std::unordered_map<std::string, ParticleGroup> MapNameToGroup;
    // Using unordered_map for O(1) ID lookup via pointer to group
    typedef std::unordered_map<int, ParticleGroup*> MapIdToGroup;

    struct State {
        MapNameToGroup groups;
        MapIdToGroup groups_by_id;
        std::vector<const ParticleGroup*> by_id; // index = group id
        int next_id = 0;
        double max_mp = 0.0;
    };

    static State& get_instance();
};

std::ostream& operator<<(std::ostream& os, const ParticleGroups& pg);
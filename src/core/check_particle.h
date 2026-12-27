#pragma once

#include "util/opic_fwd.h"

// The slow paths of the particle checks; the fast ones are inline in
// ParticleLoop (core/particle_loop.h).

// A particle in a cs_custom cell: the Lua script decides whether it moves.
// One thread at a time.
bool validate_in_custom_cell(Particle& particle);

// Check if particle will be move less then h/2. Logs the particle if not.
bool check_particle_move(const Particle& particle, const Grid& grid, const DblVector& dr);

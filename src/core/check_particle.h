#pragma once

#include "util/opic_fwd.h"

/*********************************************************
* Check if particle is active.                           *
* equation of motion is solved for active particles only *
* return true if particles is active, otherwise - false  *
*********************************************************/
bool is_particle_can_scatter(Particles& particles, index_t p, const Grid& grid, const DblVector& dr);
bool is_particle_can_move(Particles& particles, index_t p, const Grid& grid);

// Periodic axes and reflecting sides (Config::Parameters periodic_*,
// reflect_*). particle_walls_on() tells whether any is set.
// Before a move by dr: along a periodic axis r is shifted by the period
// when r + dr leaves the domain [h, (n-1) h), so that r + dr is inside; at a
// reflecting side r, dr and v are mirrored. After a move (dr = 0) the same
// brings r back inside.
bool particle_walls_on();
void apply_particle_walls(Particle& particle, DblVector& dr, const Grid& grid);

// Check if particle will be move less then h/2.
bool check_particle_move(const Particle& particle, const Grid& grid, const DblVector& dr);

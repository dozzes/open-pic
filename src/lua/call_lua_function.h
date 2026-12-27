#pragma once

bool call_lua_function(const char* func_name);

// Calls an optional hook of the main script. A missing hook is skipped; an
// error inside it throws std::runtime_error, which stops the run with a
// non-zero exit code (a run that goes on after a failed hook has lost its
// measurements or its particle injection without a trace).
void call_lua_hook(const char* func_name);

struct Particle;

bool lua_validate_particle(const Particle& particle);

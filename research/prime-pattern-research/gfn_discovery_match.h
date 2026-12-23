#pragma once

// Slot zero of the four-way replay. Each phase has an independent start
// and standalone endpoint. Keep one connected parity image across slices.
namespace parity_match {
void prepare();
void begin(int round, int phase);
double measure(int part, int count);
void end();
void release();
}

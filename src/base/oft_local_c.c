/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Environment and other supporting functions for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <signal.h>
#include <stdint.h>
#include "git_info.h"

void oft_stack_print();
void oft_finalize();
#ifdef OFT_COVERAGE
void __gcov_dump();
#endif

// Dump coverage information (needed for library usage)
void dump_cov()
{
#ifdef OFT_COVERAGE
	__gcov_dump();
#endif
}

// Print git information
void oft_print_git() {
#ifdef GITBRANCH
  printf("Base release:        %s\n",GITTAG);
  printf("Development branch:  %s\n",GITBRANCH);
  printf("Revision id:         %s\n",GITVERSION);
#else
  printf("Release version:  %s\n",GITTAG);
#endif
}

// Get build information (OFT version, git commit hash, and dirty state of the source tree)
// Strings are null-terminated and truncated to fit buffers of length `buff_len`;
// `dirty` is 1 (uncommitted changes), 0 (clean), or -1 (unknown)
void oft_get_build_info_c(char *version, char *hash, int buff_len, int *dirty) {
  snprintf(version,buff_len,"%s",OFT_VERSION_STR);
  snprintf(hash,buff_len,"%s",OFT_GIT_HASH);
  *dirty = OFT_GIT_DIRTY;
}

// Define the function to be called when ctrl-c (SIGINT) signal is sent to process
void oft_signal_handler(int signum)
{
	if (signum == SIGINT || signum == SIGTERM) {
		fprintf(stdout,"Interrupt requested: halting!\n");
		// End program
		oft_finalize();
	} else {
		// Print signal type
		switch (signum) {
		case SIGSEGV:
			fprintf(stderr,"OFT caught SIGSEGV signal\n");
			break;
		case SIGABRT:
			fprintf(stderr,"OFT caught SIGABRT signal\n");
			break;
		case SIGBUS:
			fprintf(stderr,"OFT caught SIGBUS signal\n");
			break;
		case SIGFPE:
			fprintf(stderr,"OFT caught SIGFPE signal\n");
			break;
		default:
			fprintf(stderr,"OFT caught unknown signal %d\n",signum);
			break;
		}
		// Print stacktrace
		oft_stack_print();
		if (signum != SIGABRT) {
			// Abort program
			abort();
		}
	}
}

void oft_set_signal_handlers()
{
	// Register signal handler
	signal(SIGINT, oft_signal_handler);
	signal(SIGTERM, oft_signal_handler);
	signal(SIGSEGV, oft_signal_handler);
	signal(SIGABRT, oft_signal_handler);
	signal(SIGBUS, oft_signal_handler);
	signal(SIGFPE, oft_signal_handler);
}

void oft_reset_signal_handlers()
{
	// Restore default handling of interrupt/termination signals
	signal(SIGINT, SIG_DFL);
	signal(SIGTERM, SIG_DFL);
}

// Jenkins's one_at_a_time hash
uint32_t oft_simple_hash_c(const uint8_t* key, long length, uint32_t starting_value) {
  long i = 0;
  uint32_t hash = starting_value;
  while (i != length) {
    hash += key[i++];
    hash += hash << 10;
    hash ^= hash >> 6;
  }
  hash += hash << 3;
  hash ^= hash >> 11;
  hash += hash << 15;
  return hash;
}

/*
#include <stdint.h>
int64_t oft_realtime_tick()
{
	unsigned cycles_low, cycles_high;
	asm volatile ("CPUID\n\t"
	 "RDTSC\n\t"
	 "mov %%edx, %0\n\t"
	 "mov %%eax, %1\n\t": "=r" (cycles_high), "=r" (cycles_low):: "%rax", "%rbx", "%rcx", "%rdx");
	return (int64_t) ( ((uint64_t)cycles_high << 32) | cycles_low );
}

int64_t oft_realtime_tock()
{
        unsigned cycles_low, cycles_high;
	asm volatile("RDTSCP\n\t"
	 "mov %%edx, %0\n\t"
	 "mov %%eax, %1\n\t"
	 "CPUID\n\t": "=r" (cycles_high), "=r" (cycles_low):: "%rax", "%rbx", "%rcx", "%rdx");
        return (int64_t) ( ((uint64_t)cycles_high << 32) | cycles_low );
}
*/

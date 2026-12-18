// EX03 complete cache profile on Intel Haswell-EP (E5-2680 v3, family 6 model 63; ds2 nodes).
// Accumulating variant of perf_stages_haswell.c for fine-grained marks (tens of thousands per
// run): counts are summed per stage in memory and printed once at exit, so per-mark user-space
// overhead is a few hundred instructions (no stdio per mark). Output lines are identical.
// Original header follows.
// Same revision_perf_mark() interface/output as perf_stages.c. The EPYC nodes used for the
// 9 November profile were unavailable (multi-day foreign jobs), and their LLC is not exposed
// to user-space counting, so the full L1/L2/L3 profile is measured here on one machine.
// Haswell has 4 programmable counters per thread with SMT on, so events are split into two
// passes selected by REVISION_PERF_SET, avoiding multiplexing:
//   A: L1D read accesses/misses (generic HW_CACHE_L1D), L2 demand data reads/misses
//      (raw L2_RQSTS 0x24: umask 0xE1 ALL_DEMAND_DATA_RD, umask 0x21 DEMAND_DATA_RD_MISS)
//   B: LLC read accesses/misses (generic HW_CACHE_LL, kernel maps to OFFCORE_RESPONSE)
// cycles and instructions are counted in both passes.
#define _GNU_SOURCE
#include <linux/perf_event.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <time.h>
#define MAXN 6
#define CACHE(id,op,res) ((uint64_t)(id)|((uint64_t)(op)<<8)|((uint64_t)(res)<<16))
typedef struct {const char *name;uint32_t type;uint64_t config;} ev;
static const ev setA[]={{"cycles",PERF_TYPE_HARDWARE,PERF_COUNT_HW_CPU_CYCLES},{"instructions",PERF_TYPE_HARDWARE,PERF_COUNT_HW_INSTRUCTIONS},
 {"L1D_reads",PERF_TYPE_HW_CACHE,CACHE(PERF_COUNT_HW_CACHE_L1D,PERF_COUNT_HW_CACHE_OP_READ,PERF_COUNT_HW_CACHE_RESULT_ACCESS)},
 {"L1D_read_misses",PERF_TYPE_HW_CACHE,CACHE(PERF_COUNT_HW_CACHE_L1D,PERF_COUNT_HW_CACHE_OP_READ,PERF_COUNT_HW_CACHE_RESULT_MISS)},
 {"L2_demand_reads",PERF_TYPE_RAW,0xE124},{"L2_demand_read_misses",PERF_TYPE_RAW,0x2124}};
static const ev setB[]={{"cycles",PERF_TYPE_HARDWARE,PERF_COUNT_HW_CPU_CYCLES},{"instructions",PERF_TYPE_HARDWARE,PERF_COUNT_HW_INSTRUCTIONS},
 {"LLC_reads",PERF_TYPE_HW_CACHE,CACHE(PERF_COUNT_HW_CACHE_LL,PERF_COUNT_HW_CACHE_OP_READ,PERF_COUNT_HW_CACHE_RESULT_ACCESS)},
 {"LLC_read_misses",PERF_TYPE_HW_CACHE,CACHE(PERF_COUNT_HW_CACHE_LL,PERF_COUNT_HW_CACHE_OP_READ,PERF_COUNT_HW_CACHE_RESULT_MISS)}};
static const ev *evs;static int n;
static int fds[MAXN];
static uint64_t prev[MAXN][3];
static double last_cpu;
static double cpu(){struct timespec ts;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);return ts.tv_sec+ts.tv_nsec/1e9;}
__attribute__((constructor)) static void init(){
 const char *s=getenv("REVISION_PERF_SET");
 if(s&&s[0]=='B'){evs=setB;n=4;}else{evs=setA;n=6;}
 for(int i=0;i<n;i++){
  struct perf_event_attr a;memset(&a,0,sizeof(a));a.size=sizeof(a);a.type=evs[i].type;a.config=evs[i].config;
  a.inherit=1;a.exclude_kernel=1;a.exclude_hv=1;a.read_format=PERF_FORMAT_TOTAL_TIME_ENABLED|PERF_FORMAT_TOTAL_TIME_RUNNING;
  fds[i]=syscall(__NR_perf_event_open,&a,0,-1,-1,0);
  if(fds[i]<0)fprintf(stderr,"REVISION_PERF_UNAVAILABLE %s %s\n",evs[i].name,strerror(errno));
 }
 last_cpu=cpu();
}
#define MAXS 32
static char snames[MAXS][32];static int ns;static double scpu[MAXS],sval[MAXS][MAXN];static uint64_t sen[MAXS][MAXN],srun[MAXS][MAXN],smarks[MAXS];
static int slot(const char *stage){for(int i=0;i<ns;i++)if(!strcmp(snames[i],stage))return i;
 if(ns==MAXS)return MAXS-1;strncpy(snames[ns],stage,31);return ns++;}
void revision_perf_mark(const char *stage){
 double now=cpu();int k=slot(stage);scpu[k]+=now-last_cpu;last_cpu=now;smarks[k]++;
 for(int i=0;i<n;i++)if(fds[i]>=0){uint64_t v[3];if(read(fds[i],v,sizeof(v))==sizeof(v)){
  uint64_t count=v[0]-prev[i][0],enabled=v[1]-prev[i][1],running=v[2]-prev[i][2];
  sval[k][i]+=running?((double)count*enabled/running):0.;sen[k][i]+=enabled;srun[k][i]+=running;memcpy(prev[i],v,sizeof(v));
 }}
}
__attribute__((destructor)) static void dump(){
 for(int k=0;k<ns;k++){fprintf(stderr,"REVISION_CPU %s %.9f\n",snames[k],scpu[k]);fprintf(stderr,"REVISION_MARKS %s %lu\n",snames[k],smarks[k]);
  for(int i=0;i<n;i++)if(fds[i]>=0)fprintf(stderr,"REVISION_PERF %s %s %.3f %lu %lu\n",snames[k],evs[i].name,sval[k][i],sen[k][i],srun[k][i]);}
}

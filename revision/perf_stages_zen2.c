// EX03 follow-up: model-specific L2/L3 counters for AMD Zen 2 (family 17h, model 31h;
// EPYC 7702P on ds5-01). Same revision_perf_mark() interface and output format as
// perf_stages.c, so the instrumented RedshiftMS binary and falcon_timed.py are reused
// unchanged. Generic PERF_COUNT_HW_CACHE_LL is unsupported on this node and the amd_l3
// uncore PMU needs system-wide access (perf_event_paranoid=2), so L3 is measured from
// the core side as the data source of demand L1D fills.
//
// Raw encodings (AMD PPR 17h model 31h; Linux pmu-events amd/zen2):
//   0x60 umask 0xC8  L2RequestG1 RdBlkL|RdBlkX|ChangeToX = L2 accesses from L1D misses
//   0x64 umask 0x08  L2CacheReqStat LsRdBlkC            = L2 misses from L1D misses
//   0x43 umask 0x02  LsRefillsFromSys LclCache          = L1D fills served by L3/CCX
//   0x43 umask 0x58  LsRefillsFromSys LclDram|RmtCache|RmtDram = fills from beyond L3
// Six events fit the six Zen 2 core counters, so no multiplexing is expected; the
// enabled/running scaling is still recorded and checked.
#define _GNU_SOURCE
#include <linux/perf_event.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <errno.h>
#include <time.h>
#define N 6
static const char *names[N]={"cycles","instructions","L2_dc_accesses","L2_dc_misses","L1D_fill_from_L3","L1D_fill_beyond_L3"};
static const uint64_t raw[N]={0,0,0xC860,0x0864,0x0243,0x5843};
static int fds[N];
static uint64_t prev[N][3];
static double last_cpu;
static double cpu(){struct timespec ts;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);return ts.tv_sec+ts.tv_nsec/1e9;}
__attribute__((constructor)) static void init(){
 for(int i=0;i<N;i++){
  struct perf_event_attr a;memset(&a,0,sizeof(a));a.size=sizeof(a);
  if(i<2){a.type=PERF_TYPE_HARDWARE;a.config=i==0?PERF_COUNT_HW_CPU_CYCLES:PERF_COUNT_HW_INSTRUCTIONS;}
  else{a.type=PERF_TYPE_RAW;a.config=raw[i];}
  a.inherit=1;a.exclude_kernel=1;a.exclude_hv=1;a.read_format=PERF_FORMAT_TOTAL_TIME_ENABLED|PERF_FORMAT_TOTAL_TIME_RUNNING;
  fds[i]=syscall(__NR_perf_event_open,&a,0,-1,-1,0);
  if(fds[i]<0)fprintf(stderr,"REVISION_PERF_UNAVAILABLE %s %s\n",names[i],strerror(errno));
 }
 last_cpu=cpu();
}
void revision_perf_mark(const char *stage){
 double now=cpu();fprintf(stderr,"REVISION_CPU %s %.9f\n",stage,now-last_cpu);last_cpu=now;
 for(int i=0;i<N;i++)if(fds[i]>=0){uint64_t v[3];if(read(fds[i],v,sizeof(v))==sizeof(v)){
 uint64_t count=v[0]-prev[i][0],enabled=v[1]-prev[i][1],running=v[2]-prev[i][2];
 double scaled=running?((double)count*enabled/running):0.;
 fprintf(stderr,"REVISION_PERF %s %s %.3f %lu %lu\n",stage,names[i],scaled,enabled,running);memcpy(prev[i],v,sizeof(v));
 }}
}

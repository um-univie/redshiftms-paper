#define _GNU_SOURCE
#include <linux/perf_event.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <errno.h>
#include <time.h>
static const char *names[]={"cycles","instructions","L1D_reads","L1D_read_misses","LLC_reads","LLC_read_misses"};
static int fds[6];
static uint64_t prev[6][3];
static double last_cpu;
static double cpu(){struct timespec ts;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);return ts.tv_sec+ts.tv_nsec/1e9;}
__attribute__((constructor)) static void init(){
 for(int i=0;i<6;i++){
  struct perf_event_attr a;memset(&a,0,sizeof(a));a.size=sizeof(a);a.type=i<2?PERF_TYPE_HARDWARE:PERF_TYPE_HW_CACHE;
  a.config=i==0?PERF_COUNT_HW_CPU_CYCLES:i==1?PERF_COUNT_HW_INSTRUCTIONS:(i<4?PERF_COUNT_HW_CACHE_L1D:PERF_COUNT_HW_CACHE_LL)|((uint64_t)PERF_COUNT_HW_CACHE_OP_READ<<8)|((uint64_t)(i%2?PERF_COUNT_HW_CACHE_RESULT_MISS:PERF_COUNT_HW_CACHE_RESULT_ACCESS)<<16);
  a.inherit=1;a.exclude_kernel=1;a.exclude_hv=1;a.read_format=PERF_FORMAT_TOTAL_TIME_ENABLED|PERF_FORMAT_TOTAL_TIME_RUNNING;
  fds[i]=syscall(__NR_perf_event_open,&a,0,-1,-1,0);
  if(fds[i]<0)fprintf(stderr,"REVISION_PERF_UNAVAILABLE %s %s\n",names[i],strerror(errno));
 }
 last_cpu=cpu();
}
void revision_perf_mark(const char *stage){
 double now=cpu();fprintf(stderr,"REVISION_CPU %s %.9f\n",stage,now-last_cpu);last_cpu=now;
 for(int i=0;i<6;i++)if(fds[i]>=0){uint64_t v[3];if(read(fds[i],v,sizeof(v))==sizeof(v)){
 uint64_t count=v[0]-prev[i][0],enabled=v[1]-prev[i][1],running=v[2]-prev[i][2];
 double scaled=running?((double)count*enabled/running):0.;
 fprintf(stderr,"REVISION_PERF %s %s %.3f %lu %lu\n",stage,names[i],scaled,enabled,running);memcpy(prev[i],v,sizeof(v));
 }}
}

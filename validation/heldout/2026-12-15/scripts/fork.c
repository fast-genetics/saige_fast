// Launch a fresh process for each script once its libraries have loaded.
#include <unistd.h>
#include <sys/wait.h>
#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
void startchild(char **base, int *result) {
  char path[512];
  fflush(NULL);
  pid_t p=fork();
  if (p<0) {perror("fork"); exit(111);}
  if (!p) {
    snprintf(path,sizeof(path),"%s/stdout",*base);
    if (!freopen(path,"w",stdout)) _exit(123);
    snprintf(path,sizeof(path),"%s/stderr",*base);
    if (!freopen(path,"w",stderr)) _exit(123);
    alarm(90);
    *result=-1;
  } else {
    int status=0;
    while (waitpid(p,&status,0)<0) if (errno!=EINTR) exit(112);
    *result=WIFEXITED(status)? WEXITSTATUS(status) : 128+WTERMSIG(status);
  }
}

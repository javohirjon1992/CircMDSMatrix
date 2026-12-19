#include <stdio.h>
#include <stdlib.h>
#include "mul16.h"
int main(int c, char**v){
  if(c!=5){fprintf(stderr,"Usage: bf a b c d (decimal 0..15)\n");return 2;}
  int r[4]; for(int i=0;i<4;i++){r[i]=atoi(v[i+1]);if(r[i]<0||r[i]>15)return 2;}
  int M[4][4]; for(int i=0;i<4;i++) for(int j=0;j<4;j++) M[i][j]=r[(j-i+4)%4];
  static unsigned short img[65536];
  for(int u=0;u<65536;u++){int o=0; for(int i=0;i<4;i++){int s=0; for(int j=0;j<4;j++) s^=MUL[M[i][j]][(u>>(4*j))&15]; o|=s<<(4*i);} img[u]=o;}
  long long cnt=0;
  for(int u=1;u<65536;u++) for(int w=u+1;w<65536;w++){
    int ok=1, a=u,b=w;
    for(int i=0;i<4&&ok;i++){int x=(a>>(4*i))&15,y=(b>>(4*i))&15; if(x&&y&&x!=y) ok=0;}
    if(!ok) continue;
    a=img[u]; b=img[w];
    for(int i=0;i<4&&ok;i++){int x=(a>>(4*i))&15,y=(b>>(4*i))&15; if(x&&y&&x!=y) ok=0;}
    cnt+=ok;
  }
  printf("brute force pairs = %lld\n",cnt); return 0; }

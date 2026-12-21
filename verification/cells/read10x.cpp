// Compile: c++ -O3 -std=c++17 read10x.cpp -lz -o read10x
// Usage: read10x matrix.mtx.gz row_ids.txt output.bin
// Input list is one-based. Output format is a compact row of native doubles
// per cell (number of genes, total counts, sum of log-normalised values,
// then one count for each selected gene in the input order).
#include <zlib.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <sstream>
using namespace std;
static void check(bool flag,const char *s){ if(!flag){cerr<<s<<endl;exit(1);} }
int main(int argc,char **argv){
 check(argc==4,"Supply a compressed input file, index and destination.");
 gzFile f=gzopen(argv[1],"rb");check(f,"No input");gzbuffer(f,1<<20);
 ifstream ids(argv[2]); ofstream out(argv[3],ios::binary); check(ids&&out,"Cannot open files");
 char line[8192];do{check(gzgets(f,line,sizeof(line)),"No dimensions");}while(line[0]=='%');
 int nrow=0,ncol=0,nnz=0;istringstream ss(line);ss>>nrow>>ncol>>nnz;
 check(nrow>0&&ncol>0&&nnz>0,"Invalid dimensions");
 int k=0,r=0;vector<int> lookup(nrow+1,-1);
 while(ids>>r){check(r>0&&r<=nrow&&lookup[r]<0,"Invalid row index");lookup[r]=3+k++;}
 check(k>0,"No selected features");vector<double> row(k+3,0);vector<int> counts;counts.reserve(nrow);
 auto emit=[&](){
  check(row[1]>0,"Empty column");row[0]=double(counts.size());
  long double s=0;for(int c:counts)s+=log1p(c/row[1]*10000.0);
  row[2]=double(s);out.write(reinterpret_cast<char*>(row.data()),sizeof(double)*row.size());
  counts.clear();fill(row.begin(),row.end(),0.);
 };
 int last=1,prev=0;
 for(int i=0;i<nnz;i++){
  check(gzgets(f,line,sizeof(line)),"Truncated matrix"); const char *p=line;
  auto num=[&](){while(*p==' '||*p=='\t')p++;int x=0;while(*p>='0'&&*p<='9'){x=10*x+(*p-'0');p++;}return x;};
  int a=num();int b=num();int c=num();check(a>0&&a<=nrow&&b>0&&b<=ncol&&c>0,"Invalid count entry");
  if(b!=last){check(b==last+1,"Columns not sorted");emit();prev=0;last=b;}
  check(a>prev,"Rows unsorted or duplicated");prev=a;counts.push_back(c);row[1]+=c;
  if(lookup[a]>=0)row[lookup[a]]=c;
 }
 emit();check(last==ncol,"Invalid column count");check(!gzgets(f,line,sizeof(line)),"Trailing data");
 check(gzclose(f)==Z_OK&&bool(out),"Integrity check failed");
}

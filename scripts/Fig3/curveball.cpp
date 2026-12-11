#include <random>
#include <vector>
#include <algorithm>
extern "C" void trade(unsigned char* a,int n,int p,int steps,unsigned int seed){
 std::mt19937 rng(seed); std::uniform_int_distribution<int> ri(0,n-1),rj(0,n-2);std::vector<int> pool;pool.reserve(p);
 for(int t=0;t<steps;++t){int i=ri(rng),j=rj(rng);if(j>=i)++j;pool.clear();int ni=0;
 for(int k=0;k<p;++k)if(a[i*p+k]!=a[j*p+k]){pool.push_back(k);ni+=a[i*p+k];}
 if(ni==0||ni==(int)pool.size())continue;std::shuffle(pool.begin(),pool.end(),rng);
 for(int k=0;k<(int)pool.size();++k){a[i*p+pool[k]]=k<ni;a[j*p+pool[k]]=k>=ni;}
 }
}

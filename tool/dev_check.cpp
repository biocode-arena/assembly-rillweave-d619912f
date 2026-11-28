#include <algorithm>
#include <cstdint>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
namespace fs=std::filesystem;
int b(char c){
    switch(c){
        case 'A':case 'a':return 0;
        case 'C':case 'c':return 1;
        case 'G':case 'g':return 2;
        case 'T':case 't':return 3;
        default:return -1;
    }
}
uint64_t rev(uint64_t x,int k){
    uint64_t y=0;
    for(int i=0;i<k;i++){
        y=y*4+(3-(x&3));
        x>>=2;
    }
    return y;
}
vector<pair<string,string>> fasta(string p){
    ifstream f(p);
    vector<pair<string,string>> v;
    string s;
    while(getline(f,s)){
        if(s.empty())continue;
        if(s[0]=='>')v.push_back({
            s.substr(1),""
        });
        else{
            for(char &c:s)c=toupper(c);
            v.back().second+=s;
        }
    }
    return v;
}
struct E{
    uint64_t k;
    uint32_t pos;
    uint16_t ref;
    bool ori;
    bool operator<(const E&o)const{
        return k<o.k;
    }
};
struct Hit{
    int ref,ori,diag;
    bool operator<(const Hit&o)const{
        return tie(ref,ori,diag)<tie(o.ref,o.ori,o.diag);
    }
};
struct Alignment{
    bool ok=false;
    int mismatch=0,indel=0,rs=0,re=0;
};
Alignment align_window(const string&q,int qs,int qe,const string&r,int ori,int diag){
    Alignment a;
    int expectedlo=ori?diag-qe:diag+qs,expectedhi=ori?diag-qs:diag+qe;
    int lo=max(0,expectedlo-32),hi=min<int>(r.size(),expectedhi+32);
    if(lo>=hi)return a;
    string t=r.substr(lo,hi-lo);
    if(ori){
        reverse(t.begin(),t.end());
        for(char&c:t){
            int x=b(c);
            c=x<0?'N':"TGCA"[x];
        }
    }
    int n=qe-qs,m=t.size();
    int center=ori?hi-expectedhi:expectedlo-lo,band=48,w=2*band+1,inf=100000;
    vector<int>prev(w,inf),cur(w,inf);
    vector<uint8_t>tr(size_t(n+1)*w,3);
    for(int j=max(0,center-band);j<=min(m,center+band);j++)prev[j-center+band]=0;
    for(int i=1;i<=n;i++){
        fill(cur.begin(),cur.end(),inf);
        for(int j=max(0,i+center-band);j<=min(m,i+center+band);j++){
            int z=j-i-center+band,c=inf;
            uint8_t d=3;
            if(j>0){
                c=prev[z]+(q[qs+i-1]!=t[j-1]);
                d=0;
            }
            if(z+1<w&&prev[z+1]+1<c){
                c=prev[z+1]+1;
                d=1;
            }
            if(j>0&&z>0&&cur[z-1]+1<c){
                c=cur[z-1]+1;
                d=2;
            }
            cur[z]=c;
            tr[size_t(i)*w+z]=d;
        }
        prev.swap(cur);
    }
    int jend=-1,cost=inf;
    for(int j=max(0,n+center-band);j<=min(m,n+center+band);j++){
        int c=prev[j-n-center+band];
        if(c<cost){
            cost=c;
            jend=j;
        }
    }
    if(jend<0||cost>n*.1)return a;
    int i=n,j=jend,matches=0;
    while(i){
        int z=j-i-center+band;
        if(z<0||z>=w)return Alignment{
        };
        int d=tr[size_t(i)*w+z];
        if(d==0&&j){
            a.mismatch+=q[qs+i-1]!=t[j-1];
            matches+=q[qs+i-1]==t[j-1];
            i--;
            j--;
        }else if(d==1){
            a.indel++;
            i--;
        }else if(d==2&&j){
            a.indel++;
            j--;
        }else return Alignment{
        };
    }
    a.ok=matches>n*.85;
    a.rs=ori?hi-jend:lo+j;
    a.re=ori?hi-j:lo+jend;
    return a;
}
int main(int argc,char**argv){
    vector<pair<string,string>> refs;
    for(auto&p:fs::directory_iterator(argv[1]))if(p.is_regular_file()){
        auto x=fasta(p.path());
        refs.insert(refs.end(),x.begin(),x.end());
    }
    vector<E>ix;
    uint64_t totalref=0;
    for(size_t r=0;r<refs.size();r++){
        auto&s=refs[r].second;
        totalref+=s.size();
        uint64_t x=0,y=0;
        int n=0;
        for(size_t p=0;p<s.size();p++){
            int a=b(s[p]);
            if(a<0){
                n=0;
                x=y=0;
                continue;
            }
            x=((x<<2)|a)&((1ULL<<42)-1);
            y=(y>>2)|(uint64_t(3-a)<<40);
            n++;
            if(n>=21&&p%5==0)ix.push_back({
                min(x,y),(uint32_t)p-20,(uint16_t)r,x>y
            });
        }
    }
    sort(ix.begin(),ix.end());
    cerr<<"index "<<ix.size()<<" reference seeds\n";
    auto ct=fasta(argv[2]);
    uint64_t total=0,aligned=0,mis=0,mm=0,indels=0;
    vector<int> lens,blocks;
    vector<vector<pair<int,int>>>intervals(refs.size());
    double numerator=0;
    for(auto&c:ct){
        auto&s=c.second;
        if(s.size()<500)continue;
        total+=s.size();
        lens.push_back(s.size());
        int lastref=-1,lastori=-1,lastdiag=0,blen=0;
        auto endblock=[&](){
            if(blen){
                blocks.push_back(blen);
                if(blen>=2000)numerator+=double(blen)*min(blen,50000);
                blen=0;
            }
        };
        for(int st=0;st<(int)s.size();st+=500){
            int en=min<int>(s.size(),st+500);
            if(s.size()-en>0&&s.size()-en<100)en=s.size();
            map<Hit,int>counts;
            for(int q=st;q+21<=en;q+=7){
                uint64_t x=0;
                bool ok=true;
                for(int j=0;j<21;j++){
                    int a=b(s[q+j]);
                    if(a<0){
                        ok=false;
                        break;
                    }
                    x=(x<<2)|a;
                }
                if(!ok)continue;
                uint64_t y=rev(x,21),key=min(x,y);
                auto lo=lower_bound(ix.begin(),ix.end(),E{
                    key,0,0,0
                });
                auto hi=upper_bound(lo,ix.end(),E{
                    key,0,0,0
                });
                if(hi-lo>20)continue;
                for(auto it=lo;it!=hi;it++){
                    int ori=(x>y)^it->ori;
                    int diag=ori?(int)it->pos+q+21:(int)it->pos-q;
                    counts[{
                        it->ref,ori,diag
                    }]++;
                }
            }
            Hit best{
                -1,0,0
            };
            int n=0;
            for(auto&v:counts)if(v.second>n){
                n=v.second;
                best=v.first;
            }
            if(lastref>=0){
                int prior=0;
                Hit continuity=best;
                for(auto &v:counts)if(v.first.ref==lastref&&v.first.ori==lastori&&abs(v.first.diag-lastdiag)<=50&&v.second>=n*.7&&v.second>prior){
                    prior=v.second;
                    continuity=v.first;
                }
                if(prior>=2){
                    best=continuity;
                    n=prior;
                }
            }
            bool ok=best.ref>=0&&n>=min(3,max(1,(en-st)/100));
            int valid=0,mismatch=0,rs=0,re=0;
            if(ok){
                auto al=align_window(s,st,en,refs[best.ref].second,best.ori,best.diag);
                ok=al.ok;
                if(ok){
                    valid=en-st;
                    mismatch=al.mismatch;
                    indels+=al.indel;
                    rs=al.rs;
                    re=al.re;
                }
            }
            if(ok){
                aligned+=valid;
                mm+=mismatch;
                intervals[best.ref].push_back({
                    rs,re
                });
                if(lastref==best.ref&&lastori==best.ori&&abs(lastdiag-best.diag)<=50)blen+=valid;
                else{
                    if(lastref>=0){
                        mis++;
                        cerr<<"BREAK "<<c.first<<" q="<<st<<" old="<<lastref<<","<<lastori<<","<<lastdiag<<" new="<<best.ref<<","<<best.ori<<","<<best.diag<<"\n";
                    }
                    endblock();
                    blen=valid;
                }
                lastref=best.ref;
                lastori=best.ori;
                lastdiag=best.diag;
            }else{
                endblock();
            }
            if(en==(int)s.size())break;
        }
        endblock();
    }
    uint64_t covered=0;
    for(size_t r=0;r<refs.size();r++){
        auto&v=intervals[r];
        sort(v.begin(),v.end());
        int st=-1,en=-1;
        uint64_t cov=0;
        for(auto&p:v){
            if(p.first>en){
                if(st>=0)cov+=en-st;
                st=p.first;
                en=p.second;
            }else en=max(en,p.second);
        }
        if(st>=0)cov+=en-st;
        covered+=cov;
        cerr<<refs[r].first.substr(0,60)<<"\t"<<refs[r].second.size()<<"\t"<<cov<<"\n";
    }
    sort(lens.rbegin(),lens.rend());
    sort(blocks.rbegin(),blocks.rend());
    uint64_t sum=0,n50=0,nga=0;
    for(int n:lens){
        sum+=n;
        if(sum>=total/2){
            n50=n;
            break;
        }
    }
    sum=0;
    for(int n:blocks){
        sum+=n;
        if(sum>=totalref/2){
            nga=n;
            break;
        }
    }
    double gf=double(covered)/totalref,dup=covered?double(aligned)/covered:0,err=aligned?double(mm+indels)*1e5/aligned:0,cont=total?numerator/(50000.*total):0;
    cout<<"{\"contigs\":"<<lens.size()<<",\"bases\":"<<total<<",\"N50\":"<<n50<<",\"reference_bases\":"<<totalref<<",\"aligned_bases\":"<<aligned<<",\"covered_bases\":"<<covered<<",\"genome_fraction_proxy\":"<<gf<<",\"duplication_proxy\":"<<dup<<",\"mismatches_indels_per_100kb_proxy\":"<<err<<",\"join_breaks_proxy\":"<<mis<<",\"NGA50_proxy\":"<<nga<<",\"corrected_contiguity_proxy\":"<<cont<<",\"accuracy_proxy\":"<<gf/(1+double(mis)/max<uint64_t>(1,aligned)*1e5)*(1-min(1.,abs(dup-1)))*pow(10.,-err/5000)<<",\"quality_proxy\":"<<cont*gf/(1+double(mis)/max<uint64_t>(1,aligned)*1e5)*(1-min(1.,abs(dup-1)))*pow(10.,-err/5000)<<"}\n";
}

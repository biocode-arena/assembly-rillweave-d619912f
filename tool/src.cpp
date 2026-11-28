#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/resource.h>
#include <fcntl.h>
#include <unistd.h>
#include <omp.h>
using namespace std;
namespace fs=std::filesystem;
static int THREADS=1;
static int MINCOUNT=1;
static int BRANCH_MIN=2;
static double BRANCH_RATIO=.10;
static string UNPACK;
static auto START=chrono::steady_clock::now();
static void logmsg(const string&s){
    cerr<<"[RillWeave "<<chrono::duration<double>(chrono::steady_clock::now()-START).count()<<"s] "<<s<<'\n';
}
static uint64_t mix64(uint64_t x){
    x^=x>>30;
    x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;
    x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}
static int base(char c){
    switch(c){
        case 'A':case 'a':return 0;
        case 'C':case 'c':return 1;
        case 'G':case 'g':return 2;
        case 'T':case 't':return 3;
        default:return -1;
    }
}
static char dna(int b){
    return "ACGT"[b&3];
}
static uint64_t revcode(uint64_t x,int k){
    x=~x;
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    x=__builtin_bswap64(x);
    return k==32?x:x>>(64-2*k);
}
static uint64_t code(const string&s,size_t p,int k){
    uint64_t x=0;
    for(int i=0;i<k;i++)x=(x<<2)|max(0,base(s[p+i]));
    return x;
}
static string decode(uint64_t x,int k){
    string s(k,'A');
    for(int i=k-1;i>=0;i--){
        s[i]=dna(x);
        x>>=2;
    }
    return s;
}
static string rc(string s){
    reverse(s.begin(),s.end());
    for(char &c:s){
        int b=base(c);
        c=b<0?'N':dna(3-b);
    }
    return s;
}
static string quote(const string&s){
    string z="'";
    for(char c:s)z+=c=='\''?"'\\''":string(1,c);
    return z+"'";
}
struct Input {
    string path,tech,sample;
};
static vector<Input> manifest(const string&p){
    ifstream f(p);
    if(!f)throw runtime_error("cannot read manifest: "+p);
    string l;
    getline(f,l);
    vector<Input> v;
    fs::path root=fs::absolute(p).parent_path();
    while(getline(f,l)){
        if(l.empty())continue;
        if(l.back()=='\r')l.pop_back();
        istringstream s(l);
        string a,b,c;
        getline(s,a,'\t');
        getline(s,b,'\t');
        getline(s,c,'\t');
        if(b!="illumina"&&b!="ont"&&b!="hifi")throw runtime_error("unknown technology: "+b);
        istringstream ls(c);
        string t;
        while(getline(ls,t,',')){
            fs::path path=t;
            if(path.is_relative())path=root/path;
            if(!fs::is_regular_file(path))throw runtime_error("missing reads: "+path.string());
            v.push_back({
                path.string(),b,a
            });
        }
    }
    if(v.empty())throw runtime_error("empty manifest");
    return v;
}
struct Lines {
    FILE*f=nullptr;
    vector<char> buf;
    size_t p=0,n=0;
    bool pipe=false;
    string scratch;
    Lines(const string&path):buf(1<<20){
        if(path.size()>=3&&path.substr(path.size()-3)==".gz"){
            string cmd="python3 "+quote(UNPACK)+" "+quote(path);
            if(THREADS<3){
                static uint64_t serial=0;
                scratch="rillweave-stream-"+to_string(getpid())+"-"+to_string(serial++);
                cmd+=" > "+quote(scratch);
                if(system(cmd.c_str())){
                    unlink(scratch.c_str());
                    throw runtime_error("read decompression failed");
                }
                f=fopen(scratch.c_str(),"rb");
            }else{
                f=popen(cmd.c_str(),"r");
                pipe=true;
            }
        }else f=fopen(path.c_str(),"rb");
        if(!f)throw runtime_error("cannot open input");
    }
    bool line(string&s){
        s.clear();
        while(true){
            if(p==n){
                n=fread(buf.data(),1,buf.size(),f);
                p=0;
                if(!n)return !s.empty();
            }
            size_t a=p;
            while(p<n&&buf[p]!='\n')p++;
            s.append(buf.data()+a,p-a);
            if(p<n){
                p++;
                if(!s.empty()&&s.back()=='\r')s.pop_back();
                return true;
            }
        }
    }
    void close(){
        if(f){
            int r=pipe?pclose(f):fclose(f);
            f=nullptr;
            if(!scratch.empty())unlink(scratch.c_str());
            if(r)throw runtime_error("read decompression failed");
        }
    }
    ~Lines(){
        if(f){
            if(pipe)pclose(f);
            else fclose(f);
        }
        if(!scratch.empty())unlink(scratch.c_str());
    }
};
template<class F> static void readfastq(const Input&i,F fn){
    Lines f(i.path);
    string h,s,p,q;
    uint64_t n=0;
    while(f.line(h)){
        if(h.empty())continue;
        if(h[0]!='@')throw runtime_error("FASTQ header expected in "+i.path);
        if(!f.line(s)||!f.line(p)||!f.line(q)||s.size()!=q.size())throw runtime_error("truncated FASTQ in "+i.path);
        fn(s,q);
        n++;
    }
    f.close();
    logmsg("read "+to_string(n)+" records from "+fs::path(i.path).filename().string());
}
struct Mapped{
    int fd=-1;
    size_t n=0;
    uint8_t*p=nullptr;
    Mapped(const string&s){
        fd=open(s.c_str(),O_RDONLY);
        if(fd<0)throw runtime_error("cannot map "+s);
        struct stat st;
        fstat(fd,&st);
        n=st.st_size;
        if(n){
            p=(uint8_t*)mmap(nullptr,n,PROT_READ,MAP_SHARED,fd,0);
            if(p==MAP_FAILED)throw runtime_error("mmap failed");
        }
    }
    ~Mapped(){
        if(p&&p!=MAP_FAILED)munmap(p,n);
        if(fd>=0)close(fd);
    }
};
template<class T>struct FlexArray{
    vector<T>memory;
    T*ptr=nullptr;
    size_t count=0,bytes=0;
    int fd=-1;
    string file;
    FlexArray(size_t n,T initial,const string&path):count(n),bytes(n*sizeof(T)),file(path){
        size_t threshold=getenv("RILL_MMAP_BYTES")?max<uint64_t>(1,strtoull(getenv("RILL_MMAP_BYTES"),nullptr,10)):(512ULL<<20);
        if(bytes<threshold){
            memory.assign(n,initial);
            ptr=memory.data();
        }else{
            fd=open(path.c_str(),O_RDWR|O_CREAT|O_TRUNC,0600);
            if(fd<0||ftruncate(fd,bytes))throw runtime_error("cannot create graph index");
            ptr=(T*)mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
            if(ptr==MAP_FAILED)throw runtime_error("cannot map graph index");
            if(initial!=T(0))fill(ptr,ptr+n,initial);
            madvise(ptr,bytes,MADV_RANDOM);
        }
    }
    T&operator[](size_t i){
        return ptr[i];
    }
    const T&operator[](size_t i)const{
        return ptr[i];
    }
    void release_pages(){
        if(fd>=0){
            msync(ptr,bytes,MS_ASYNC);
            madvise(ptr,bytes,MADV_DONTNEED);
        }
    }
    ~FlexArray(){
        if(fd>=0){
            munmap(ptr,bytes);
            close(fd);
            unlink(file.c_str());
        }
    }
};
static vector<uint8_t> pack(const string&s){
    vector<uint8_t> p((s.size()+3)/4,0);
    for(size_t i=0;i<s.size();i++)p[i/4]|=max(0,base(s[i]))<<(2*(i%4));
    return p;
}
static string unpack(const uint8_t*p,size_t n){
    string s(n,'A');
    for(size_t i=0;i<n;i++)s[i]=dna(p[i/4]>>(2*(i%4)));
    return s;
}
struct PackedSeq {
    uint64_t offset;
    uint32_t len;
};
static void write_packed(FILE*f,const string&s){
    uint32_t n=s.size();
    auto p=pack(s);
    flockfile(f);
    fwrite(&n,4,1,f);
    fwrite(p.data(),1,p.size(),f);
    funlockfile(f);
}
static vector<PackedSeq>scan_packed(const Mapped&m){
    vector<PackedSeq>v;
    size_t p=0;
    while(p<m.n){
        uint32_t n;
        if(p+4>m.n)throw runtime_error("truncated sequence archive");
        memcpy(&n,m.p+p,4);
        p+=4;
        if(!n||p+(uint64_t(n)+3)/4>m.n)throw runtime_error("invalid sequence archive");
        v.push_back({
            p,n
        });
        p+=(uint64_t(n)+3)/4;
    }
    return v;
}
static void archive_contigs(const string&path,vector<string>&contigs,bool append=false){
    FILE*f=fopen(path.c_str(),append?"ab":"wb");
    if(!f)throw runtime_error("cannot write contig archive");
    for(auto&s:contigs){
        if(s.size()>=500)write_packed(f,s);
        string().swap(s);
    }
    fclose(f);
    vector<string>().swap(contigs);
}
static int bits(unsigned x){
    return __builtin_popcount(x);
}
static uint8_t cmask(uint8_t x){
    return ((x&1)<<3)|((x&2)<<1)|((x&4)>>1)|((x&8)>>3);
}
using GCode=__uint128_t;
static int K=31;
static GCode KMASK=(GCode(1)<<62)-1;
static uint64_t ghash(GCode x){
    return mix64(uint64_t(x))^mix64(uint64_t(x>>64));
}
static GCode gcode(const string&s,size_t p,int k){
    GCode x=0;
    for(int i=0;i<k;i++)x=(x<<2)|max(0,base(s[p+i]));
    return x;
}
static GCode grev(GCode x,int k){
    if(k<=32)return revcode(uint64_t(x),k);
    GCode y=(GCode(revcode(uint64_t(x),32))<<64)|revcode(uint64_t(x>>64),32);
    return y>>(128-2*k);
}
static string gdecode(GCode x,int k){
    string s(k,'A');
    for(int i=k-1;i>=0;i--){
        s[i]=dna(uint64_t(x));
        x>>=2;
    }
    return s;
}
struct Entry {
    GCode key=0;
    uint16_t cov=0;
    uint8_t ec[8]={
    };
    uint8_t used=0, pad[5]={
    };
};
// Budget the actual hash-table allocations, including a table's growth copy.
struct TableBudgetExceeded {
};
static atomic<uint64_t> TABLE_BYTES{
    0
};
static uint64_t TABLE_LIMIT=8ULL<<30;
static void reserve_table(uint64_t bytes){
    uint64_t old=TABLE_BYTES.load(memory_order_relaxed);
    do{
        if(bytes>TABLE_LIMIT||old>TABLE_LIMIT-bytes)throw TableBudgetExceeded{
        };
    } while(!TABLE_BYTES.compare_exchange_weak(old,old+bytes,memory_order_relaxed));
}
static void release_table(uint64_t bytes){
    TABLE_BYTES.fetch_sub(bytes,memory_order_relaxed);
}
struct Table{
    vector<Entry>t;
    size_t n=0;
    Table(size_t cap=1024){
        uint64_t bytes=cap*sizeof(Entry);
        reserve_table(bytes);
        try{
            t.resize(cap);
        }catch(...){
            release_table(bytes);
            throw;
        }
    }
    Table(const Table&)=delete;
    Table&operator=(const Table&)=delete;
    ~Table(){
        uint64_t bytes=t.size()*sizeof(Entry);
        vector<Entry>().swap(t);
        release_table(bytes);
    }
    size_t find(GCode key)const{
        size_t i=ghash(key)&(t.size()-1);
        while(t[i].key&&t[i].key!=key+1)i=(i+1)&(t.size()-1);
        return i;
    }
    void grow(){
        uint64_t oldbytes=t.size()*sizeof(Entry),newbytes=oldbytes*2;
        reserve_table(newbytes);
        vector<Entry>fresh;
        try{
            fresh.resize(t.size()*2);
        }catch(...){
            release_table(newbytes);
            throw;
        }
        fresh.swap(t);
        for(auto&e:fresh)if(e.key)t[find(e.key-1)]=e;
        vector<Entry>().swap(fresh);
        release_table(oldbytes);
    }
    Entry&add(GCode key){
        if((n+1)*10>t.size()*7)grow();
        size_t i=find(key);
        if(!t[i].key){
            t[i].key=key+1;
            n++;
        }
        return t[i];
    }
    Entry*get(GCode key){
        size_t i=find(key);
        return t[i].key?&t[i]:nullptr;
    }
};
#pragma pack(push,1)
struct UnitHeader {
    uint32_t len;
    float cov;
    uint8_t left,right;
};
struct Event {
    GCode key;
    uint32_t end;
    uint8_t base;
};
#pragma pack(pop)
static void writeunit(FILE*f,const string&s,float cov,uint8_t left,uint8_t right){
    UnitHeader h{
        (uint32_t)s.size(),cov,left,right
    };
    fwrite(&h,sizeof(h),1,f);
    auto p=pack(s);
    fwrite(p.data(),1,p.size(),f);
}
struct Unit {
    string seq;
    float cov=0;
    array<vector<uint32_t>,2> adj;
    bool dead=false;
    uint8_t left=0,right=0;
};
static vector<Unit> loadunits(const string&path){
    Mapped m(path);
    vector<Unit> v;
    size_t p=0;
    while(p<m.n){
        UnitHeader h;
        memcpy(&h,m.p+p,sizeof(h));
        p+=sizeof(h);
        if(h.len<K||p+(h.len+3)/4>m.n)throw runtime_error("invalid unitig file");
        Unit u;
        u.seq=unpack(m.p+p,h.len);
        p+=(h.len+3)/4;
        u.cov=h.cov;
        u.left=h.left;
        u.right=h.right;
        v.push_back(move(u));
    }
    return v;
}
static uint8_t maskof(const Entry&e,bool right){
    uint8_t m=0;
    int most=0;
    for(int b=0;b<4;b++)most=max<int>(most,e.ec[(right?4:0)+b]);
    int minimum=BRANCH_MIN&&most>=BRANCH_MIN?max(2,int(ceil(most*BRANCH_RATIO))):1;
    for(int b=0;b<4;b++)if(e.ec[(right?4:0)+b]>=minimum)m|=1<<b;
    return m;
}
struct Step{
    Entry*e;
    GCode key;
    bool rev;
};
static Step step(Table&t,Entry&e,bool rev,bool forward){
    bool side=forward?!rev:rev;
    uint8_t m=maskof(e,side);
    if(bits(m)!=1)return {
        nullptr,0,0
    };
    int b=__builtin_ctz(m);
    GCode x=e.key-1;
    if(side)x=((x<<2)|b)&KMASK;
    else x=(x>>2)|(GCode(b)<<(2*(K-1)));
    GCode y=grev(x,K);
    bool r=x>y;
    GCode key=min(x,y);
    return {
        t.get(key),key,(bool)(r^rev)
    };
}
static bool connect(Table&t,Entry&e,bool rev,bool forward,Step &s){
    s=step(t,e,rev,forward);
    if(!s.e||s.e->cov<MINCOUNT)return false;
    bool nextside=forward?s.rev:!s.rev;
    if(bits(maskof(*s.e,nextside))!=1)return false;
    Step back=step(t,*s.e,s.rev,!forward);
    return back.key==e.key-1&&back.rev==rev;
}
static uint64_t bucketgraph(const string&path,const string&out){
    FILE*f=fopen(path.c_str(),"rb");
    if(!f)throw runtime_error("missing partition");
    unique_ptr<FILE,decltype(&fclose)>input_guard(f,&fclose);
    Table t;
    uint16_t len;
    uint8_t flags;
    vector<uint8_t> p(16384);
    while(fread(&len,2,1,f)==1){
        if(fread(&flags,1,1,f)!=1)throw runtime_error("partition truncated");
        size_t nb=(len+3)/4;
        if(p.size()<nb)p.resize(nb);
        if(fread(p.data(),1,nb,f)!=nb)throw runtime_error("partition truncated");
        string s=unpack(p.data(),len);
        GCode x=0,y=0;
        for(int j=0;j<len;j++){
            int b=base(s[j]);
            x=((x<<2)|b)&KMASK;
            y=(y>>2)|(GCode(3-b)<<(2*(K-1)));
            if(j<K-1)continue;
            int start=j-K+1;
            if((flags&1)&&start==0)continue;
            if((flags&2)&&j==len-1)continue;
            bool r=x>y;
            Entry&e=t.add(min(x,y));
            if(e.cov<65535)e.cov++;
            if(start>0){
                int a=base(s[start-1]);
                int z=r?4+3-a:a;
                if(e.ec[z]<255)e.ec[z]++;
            }
            if(j+1<len){
                int a=base(s[j+1]);
                int z=r?3-a:4+a;
                if(e.ec[z]<255)e.ec[z]++;
            }
        }
    }
    input_guard.reset();
    uint64_t nunits=0;
    FILE*g=fopen(out.c_str(),"wb");
    if(!g)throw runtime_error("cannot write unitigs");
    auto walk=[&](Entry &first,bool rev){
        string seq=gdecode(first.key-1,K);
        if(rev)seq=rc(seq);
        uint8_t left=rev?cmask(maskof(first,1)):maskof(first,0);
        Entry*cur=&first;
        bool dir=rev;
        uint64_t cov=0,n=0;
        while(true){
            cur->used=1;
            cov+=cur->cov;
            n++;
            Step st;
            if(!connect(t,*cur,dir,true,st)||st.e->used)break;
            GCode x=st.e->key-1;
            if(st.rev)x=grev(x,K);
            seq+=dna(x);
            cur=st.e;
            dir=st.rev;
        }
        uint8_t right=dir?cmask(maskof(*cur,0)):maskof(*cur,1);
        writeunit(g,seq,double(cov)/n,left,right);
        nunits++;
    };
    for(auto&e:t.t)if(e.key&&e.cov>=MINCOUNT&&!e.used){
        Step a,b;
        bool l=connect(t,e,0,false,a),r=connect(t,e,0,true,b);
        if(!l)walk(e,0);
        else if(!r)walk(e,1);
    }
    for(auto&e:t.t)if(e.key&&e.cov>=MINCOUNT&&!e.used)walk(e,0);
    fclose(g);
    return nunits;
}
static size_t trimmed_length(const string&s,const string&q){
    size_t end=s.size();
    const string adapters[]={
        "AGATCGGAAGAGC","CTGTCTCTTATACACATCT"
    };
    for(auto&a:adapters){
        size_t found=s.find(a.substr(0,12));
        if(found!=string::npos)end=min(end,found);
    }
    for(size_t p=0;p<end;p++){
        size_t n=min<size_t>(13,s.size()-p);
        if(n<8)continue;
        int errors=0;
        for(size_t j=0;j<n;j++){
            errors+=s[p+j]!=adapters[0][j];
            if(errors>(n>=12?1:0))break;
        }
        if(errors<=(n>=12?1:0)){
            end=p;
            break;
        }
    } while(end>0&&q[end-1]<43)end--;
    return end;
}
static void cache_record(FILE*f,const string&s,const string&q){
    if(s.size()<K)return;
    for(size_t start=0;start<s.size();start+=60000){
        size_t len=min<size_t>(60000,s.size()-start);
        if(len<K)break;
        uint16_t n=len;
        auto p=pack(s.substr(start,len));
        string tiers(len,'A');
        for(size_t j=0;j<len;j++){
            int v=base(s[start+j])<0?0:q[start+j]-33;
            tiers[j]=dna(v<5?0:v<15?1:v<25?2:3);
        }
        auto t=pack(tiers);
        fwrite(&n,2,1,f);
        fwrite(p.data(),1,p.size(),f);
        fwrite(t.data(),1,t.size(),f);
    }
}
template<class F>static void cached_short(const string&file,F fn,uint64_t limit=UINT64_MAX){
    FILE*f=fopen(file.c_str(),"rb");
    if(!f)throw runtime_error("missing short-read cache");
    uint16_t len;
    vector<uint8_t>p(16384),q(16384);
    while(limit--&&fread(&len,2,1,f)==1){
        size_t n=(len+3)/4;
        if(fread(p.data(),1,n,f)!=n||fread(q.data(),1,n,f)!=n)throw runtime_error("truncated short-read cache");
        string s=unpack(p.data(),len),qual(len,'!');
        for(int i=0;i<len;i++)qual[i]="!+5I"[(q[i/4]>>(2*(i%4)))&3];
        fn(s,qual);
    }
    fclose(f);
}
static bool merge_pair(const string&a,const string&aq,const string&rawb,const string&rawbq,string&out,string&oq){
    if(a.size()<35||rawb.size()<35)return false;
    string b=rc(rawb),bq=rawbq;
    reverse(bq.begin(),bq.end());
    vector<int>ds;
    for(int q=0;q+15<=(int)b.size();q+=11){
        string seed=b.substr(q,15);
        size_t p=a.find(seed);
        int seen=0;
        while(p!=string::npos&&seen++<4){
            int d=(int)p-q;
            if(d>=-10&&d<=(int)a.size()-35)ds.push_back(d);
            p=a.find(seed,p+1);
        }
    }
    sort(ds.begin(),ds.end());
    ds.erase(unique(ds.begin(),ds.end()),ds.end());
    int best=-1000000,second=-1000000,offset=0;
    for(int d:ds){
        int lo=max(0,d),hi=min<int>(a.size(),d+b.size()),m=0,err=0;
        array<int,4>freq{
        };
        if(hi-lo<35)continue;
        for(int p=lo;p<hi;p++){
            m+=a[p]==b[p-d];
            err+=a[p]!=b[p-d];
            int x=base(a[p]);
            if(x>=0)freq[x]++;
        }
        if(err>max(2,int((hi-lo)*.055))||*max_element(freq.begin(),freq.end())>(hi-lo)*.8)continue;
        int score=3*m-8*err;
        if(score>best){
            second=best;
            best=score;
            offset=d;
        }else second=max(second,score);
    }
    if(best<70||best-second<15)return false;
    int lo=min(0,offset),hi=max<int>(a.size(),offset+b.size());
    out.resize(hi-lo);
    oq.resize(hi-lo);
    for(int p=lo;p<hi;p++){
        bool x=p>=0&&p<(int)a.size(),y=p-offset>=0&&p-offset<(int)b.size();
        char c,q;
        if(x&&y){
            char aa=a[p],bb=b[p-offset];
            int qa=aq[p]-33,qb=bq[p-offset]-33;
            if(aa==bb){
                c=aa;
                q=char(33+min(41,qa+qb));
            }else{
                c=qa>=qb?aa:bb;
                q=char(33+min(40,max(2,abs(qa-qb))));
            }
        }else if(x){
            c=a[p];
            q=aq[p];
        }else{
            c=b[p-offset];
            q=bq[p-offset];
        }
        out[p-lo]=c;
        oq[p-lo]=q;
    }
    return true;
}
static void prepare_short(const vector<Input>&inputs,const string&file,const string&pairfile){
    FILE*f=fopen(file.c_str(),"wb");
    FILE*pairs=fopen(pairfile.c_str(),"wb");
    if(!f||!pairs)throw runtime_error("cannot create short-read cache");
    uint64_t nr=0,np=0,nmerge=0,bases=0;
    for(size_t i=0;i<inputs.size();i++)if(inputs[i].tech=="illumina"){
        if(i+1<inputs.size()&&inputs[i+1].tech=="illumina"&&inputs[i+1].sample==inputs[i].sample){
            Lines fa(inputs[i].path),fb(inputs[i+1].path);
            string ah,as,ap,aq,bh,bs,bp,bq,merged,mq;
            while(fa.line(ah)){
                if(!fa.line(as)||!fa.line(ap)||!fa.line(aq)||!fb.line(bh)||!fb.line(bs)||!fb.line(bp)||!fb.line(bq)||as.size()!=aq.size()||bs.size()!=bq.size())throw runtime_error("paired FASTQ records disagree");
                as.resize(trimmed_length(as,aq));
                aq.resize(as.size());
                bs.resize(trimmed_length(bs,bq));
                bq.resize(bs.size());
                nr+=2;
                np++;
                if(!getenv("RILL_NO_MERGE")&&merge_pair(as,aq,bs,bq,merged,mq)){
                    cache_record(f,merged,mq);
                    bases+=merged.size();
                    nmerge++;
                }else{
                    cache_record(f,as,aq);
                    cache_record(f,bs,bq);
                    if(as.size()>=size_t(K)&&bs.size()>=size_t(K)&&as.size()<=60000&&bs.size()<=60000){
                        cache_record(pairs,as,aq);
                        string forward=rc(bs),quality=bq;
                        reverse(quality.begin(),quality.end());
                        cache_record(pairs,forward,quality);
                    }
                    bases+=as.size()+bs.size();
                }
            }
            if(fb.line(bh))throw runtime_error("paired FASTQ files have unequal record counts");
            fa.close();
            fb.close();
            i++;
        }else readfastq(inputs[i],[&](const string&raw,const string&q){
            string s=raw.substr(0,trimmed_length(raw,q));
            cache_record(f,s,q);
            nr++;
            bases+=s.size();
        });
    }
    fclose(f);
    fclose(pairs);
    logmsg("prepared "+to_string(nr)+" reads; merged "+to_string(nmerge)+" of "+to_string(np)+" pairs; retained "+to_string(bases)+" fragment bases");
}
struct Spectrum {
    vector<uint8_t> a,b,c,counts_exact;
    vector<uint64_t>keys_exact;
    size_t n_exact=0;
    bool exact=false;
    uint64_t mask=0;
    const int k=21;
    uint64_t kmask=(1ULL<<42)-1;
    Spectrum(uint64_t input){
        if(input<(64ULL<<20)&&!getenv("RILL_SKETCH")){
            exact=true;
            return;
        }
        size_t n=1ULL<<29;
        while(n<input*2&&n<(1ULL<<33))n*=2;
        a.resize(n/4);
        b.resize(n/4);
        c.resize(n/4);
        mask=n-1;
    }
    size_t slot(uint64_t x)const{
        size_t pos=mix64(x)&(keys_exact.size()-1);
        while(keys_exact[pos]&&keys_exact[pos]!=x+1)pos=(pos+1)&(keys_exact.size()-1);
        return pos;
    }
    void grow_exact(){
        auto old=move(keys_exact);
        auto counts=move(counts_exact);
        keys_exact.assign(old.size()*2,0);
        counts_exact.assign(old.size()*2,0);
        for(size_t i=0;i<old.size();i++)if(old[i]){
            size_t pos=slot(old[i]-1);
            keys_exact[pos]=old[i];
            counts_exact[pos]=counts[i];
        }
    }
    uint8_t get(uint64_t x)const{
        x=min(x,revcode(x,k));
        if(exact)return counts_exact[slot(x)];
        uint64_t h=mix64(x),g=mix64(x^0x9e3779b97f4a7c15ULL),i=h&mask,j=(h>>29)&mask,z=g&mask;
        return min((a[i/4]>>(2*(i%4)))&3,min((b[j/4]>>(2*(j%4)))&3,(c[z/4]>>(2*(z%4)))&3));
    }
    static void sat_inc(uint8_t&v,int shift,int maximum){
        uint8_t old=__atomic_load_n(&v,__ATOMIC_RELAXED);
        while(true){
            if(((old>>shift)&maximum)==maximum)return;
            uint8_t desired=old+(1<<shift);
            if(__atomic_compare_exchange_n(&v,&old,desired,true,__ATOMIC_RELAXED,__ATOMIC_RELAXED))return;
        }
    }
    void atomic_add(uint64_t x){
        x=min(x,revcode(x,k));
        if(exact){
            size_t p=mix64(x)&(keys_exact.size()-1);
            while(true){
                uint64_t old=__atomic_load_n(&keys_exact[p],__ATOMIC_RELAXED);
                if(old==x+1)break;
                if(!old){
                    uint64_t zero=0;
                    if(__atomic_compare_exchange_n(&keys_exact[p],&zero,x+1,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED))break;
                    if(zero==x+1)break;
                }
                p=(p+1)&(keys_exact.size()-1);
            }
            sat_inc(counts_exact[p],0,255);
            return;
        }
        uint64_t h=mix64(x),g=mix64(x^0x9e3779b97f4a7c15ULL),i=h&mask,j=(h>>29)&mask,z=g&mask;
        sat_inc(a[i/4],2*(i%4),3);
        sat_inc(b[j/4],2*(j%4),3);
        sat_inc(c[z/4],2*(z%4),3);
    }
    void count(const string&cache){
        if(exact){
            vector<uint8_t>registers(16384,0);
            cached_short(cache,[&](const string&s,const string&q){
                uint64_t x=0;
                int n=0;
                for(size_t i=0;i<s.size();i++){
                    int v=base(s[i]);
                    if(v<0||q[i]<38){
                        n=0;
                        x=0;
                        continue;
                    }
                    x=((x<<2)|v)&kmask;
                    if(++n>=k){
                        uint64_t h=mix64(min(x,revcode(x,k))),hi=h>>14;
                        int rank=hi?__builtin_clzll(hi)-13:51;
                        auto&z=registers[h&16383];
                        z=max<int>(z,rank);
                    }
                }
            });
            double sum=0;
            int zeros=0;
            for(auto v:registers){
                sum+=ldexp(1.,-v);
                zeros+=v==0;
            }
            double estimate=.7213/(1+1.079/16384)*16384.*16384/sum;
            if(zeros&&estimate<2.5*16384)estimate=16384*log(16384./zeros);
            size_t capacity=1024;
            while(capacity<estimate*2.0)capacity*=2;
            if(capacity>(1ULL<<28)){
                exact=false;
                size_t bins=1ULL<<29;
                while(bins<estimate*6&&bins<(1ULL<<33))bins*=2;
                a.assign(bins/4,0);
                b.assign(bins/4,0);
                c.assign(bins/4,0);
                mask=bins-1;
            }else{
                keys_exact.assign(capacity,0);
                counts_exact.assign(capacity,0);
            }
            logmsg("estimated "+to_string(uint64_t(estimate))+" distinct correction k-mers");
        }
        vector<pair<string,string>>batch;
        batch.reserve(16384);
        auto flush=[&](){
#pragma omp parallel for num_threads(THREADS) schedule(static)
            for(size_t r=0;r<batch.size();r++){
                auto&s=batch[r].first;
                auto&q=batch[r].second;
                uint64_t x=0;
                int n=0;
                for(size_t i=0;i<s.size();i++){
                    int v=base(s[i]);
                    if(v<0||q[i]<38){
                        n=0;
                        x=0;
                        continue;
                    }
                    x=((x<<2)|v)&kmask;
                    if(++n>=k)atomic_add(x);
                }
            }
            batch.clear();
        };
        cached_short(cache,[&](const string&s,const string&q){
            batch.push_back({
                s,q
            });
            if(batch.size()==16384)flush();
        });
        if(!batch.empty())flush();
        logmsg("built short-read correction spectrum ("+to_string((a.size()*3+keys_exact.size()*9)/1024/1024)+" MiB)");
    }
    vector<int> junctions(const string&s,int threshold)const{
        vector<int>out;
        if(s.size()<size_t(2*k+4))return out;
        vector<uint8_t>counts(s.size()-k+1);
        uint64_t x=0;
        for(size_t i=0;i<s.size();i++){
            x=((x<<2)|max(0,base(s[i])))&kmask;
            if(i>=size_t(k-1))counts[i-k+1]=get(x);
        }
        size_t p=0;
        while(p<counts.size()){
            if(counts[p]>=2){
                p++;
                continue;
            }
            size_t begin=p;
            while(p<counts.size()&&counts[p]<2)p++;
            size_t len=p-begin;
            if(len>=size_t(k-3)&&len<=size_t(k-1)&&begin>=2&&p+1<counts.size()&&counts[begin-1]>=threshold&&counts[begin-2]>=threshold&&counts[p]>=threshold&&counts[p+1]>=threshold)out.push_back(begin+k-1);
        }
        return out;
    }
    int fix(string&s,const string&q)const{
        if(s.size()<size_t(k+5))return 0;
        int changes=0;
        bool supported=s.size()>=500;
        for(int direction=0;direction<2;direction++){
            uint64_t xx=0;
            int valid=0,trusted=0;
            for(int p=0;p<(int)s.size();p++){
                int orig=base(s[p]);
                if(orig<0){
                    valid=trusted=0;
                    xx=0;
                    continue;
                }
                uint64_t prefix=(xx<<2)&kmask;
                uint64_t current=prefix|orig;
                xx=current;
                if(++valid<k)continue;
                int cv=get(current);
                if(cv>=2){
                    trusted++;
                    if(trusted>=3)supported=true;
                    continue;
                }
                if(trusted<3){
                    trusted=0;
                    continue;
                }
                double scores[4];
                int cc[4];
                for(int v=0;v<4;v++){
                    uint64_t z=prefix|v;
                    cc[v]=get(z);
                    scores[v]=log1p(cc[v]);
                    for(int j=1;j<=4&&p+j<(int)s.size();j++){
                        int w=base(s[p+j]);
                        if(w<0)break;
                        z=((z<<2)|w)&kmask;
                        scores[v]+=log1p(get(z));
                    }
                }
                int winner=orig;
                for(int v=0;v<4;v++)if(scores[v]>scores[winner])winner=v;
                double second=-1;
                for(int v=0;v<4;v++)if(v!=winner)second=max(second,scores[v]);
                if(winner!=orig&&cc[winner]>=2&&scores[winner]>scores[orig]+1.0&&scores[winner]>second+.5){
                    s[p]=dna(winner);
                    changes++;
                    xx=prefix|winner;
                    trusted++;
                }else trusted=0;
            }
            s=rc(move(s));
        }
        return supported?changes:-1;
    }
};
static void partitions(const vector<Input>&inputs,const string&dir,int nb,const string&cache,bool correct,const string&seedfile,const string&savepath){
    uint64_t inputbytes=0;
    for(auto&i:inputs)if(i.tech=="illumina")inputbytes+=fs::file_size(i.path);
    unique_ptr<Spectrum>spectrum;
    if(correct&&!getenv("RILL_NO_CORRECT")){
        spectrum=make_unique<Spectrum>(inputbytes);
        spectrum->count(cache);
    }
    int junction_threshold=0;
    if(spectrum&&getenv("RILL_JUNCTION")&&!getenv("RILL_NO_JUNCTION")){
        uint64_t total=0,found=0;
        cached_short(cache,[&](const string&raw,const string&q){
            string s=raw;
            if(spectrum->fix(s,q)>=0){
                total++;
                found+=!spectrum->junctions(s,3).empty();
            }
        },20000);
        junction_threshold=found>total*.003?2:3;
        logmsg("short-read junction filter threshold "+to_string(junction_threshold)+"; diagnostic junctions "+to_string(found)+"/"+to_string(total));
    }
    FILE*savecache=savepath.empty()?nullptr:fopen(savepath.c_str(),"wb");
    if(!savepath.empty()&&!savecache)throw runtime_error("cannot save corrected fragments");
    vector<FILE*>files(nb);
    vector<vector<char>>buffers(nb);
    for(int i=0;i<nb;i++){
        files[i]=fopen((dir+"/p"+to_string(i)).c_str(),"wb");
        if(!files[i])throw runtime_error("cannot create graph partition");
        buffers[i].resize(1<<16);
        setvbuf(files[i],buffers[i].data(),_IOFBF,buffers[i].size());
    }
    vector<vector<vector<uint8_t>>>pending(THREADS,vector<vector<uint8_t>>(nb));
    uint64_t nr=0,bases=0,segments=0,corrected=0,junctioncuts=0;
    const int M=13;
    uint64_t mmask=(1ULL<<(2*M))-1;
    auto emit=[&](const string&raw,const string&q,int tid){
        uint64_t nseg=0;
        size_t a=0;
        while(a<raw.size()){
            while(a<raw.size()&&(base(raw[a])<0||q[a]<38))a++;
            size_t end=a;
            while(end<raw.size()&&base(raw[end])>=0&&q[end]>=38)end++;
            if(end-a>=K){
                string s=raw.substr(a,end-a);
                vector<int>bins(s.size()-K+1);
                uint64_t x=0,y=0;
                vector<pair<uint64_t,int>>deque(s.size());
                int lo=0,hi=0;
                for(int j=0;j<(int)s.size();j++){
                    int b=base(s[j]);
                    x=((x<<2)|b)&mmask;
                    y=(y>>2)|(uint64_t(3-b)<<(2*(M-1)));
                    if(j<M-1)continue;
                    uint64_t h=mix64(min(x,y));
                    while(hi>lo&&deque[hi-1].first>=h)hi--;
                    deque[hi++]={
                        h,j-M+1
                    };
                    while(lo<hi&&deque[lo].second<j-K+1)lo++;
                    if(j>=K-1)bins[j-K+1]=(deque[lo].first>>32)&(nb-1);
                }
                size_t st=0;
                while(st<bins.size()){
                    size_t en=st+1;
                    while(en<bins.size()&&bins[en]==bins[st])en++;
                    size_t l=st?st-1:st,r=min(s.size(),en+K);
                    uint8_t flags=(st?1:0)|((en<bins.size())?2:0);
                    uint16_t len=r-l;
                    int bucket=bins[st];
                    auto&buf=pending[tid][bucket];
                    size_t old=buf.size();
                    buf.resize(old+3+(len+3)/4,0);
                    memcpy(buf.data()+old,&len,2);
                    buf[old+2]=flags;
                    for(int j=0;j<len;j++)buf[old+3+j/4]|=base(s[l+j])<<(2*(j%4));
                    if(buf.size()>32768){
                        fwrite(buf.data(),1,buf.size(),files[bucket]);
                        buf.clear();
                    }
                    nseg++;
                    st=en;
                }
            }
            a=end+1;
        }
        return nseg;
    };
    vector<pair<string,string>>batch;
    batch.reserve(8192);
    auto process=[&](){
        uint64_t nc=0,ns=0,bs=0,nj=0;
#pragma omp parallel for num_threads(THREADS) schedule(static) reduction(+:nc,ns,bs,nj)
        for(size_t i=0;i<batch.size();i++){
            auto&raw=batch[i].first;
            auto&q=batch[i].second;
            if(spectrum){
                string before=raw;
                int fixed=spectrum->fix(raw,q);
                if(fixed<0){
                    raw.clear();
                    q.clear();
                    continue;
                }
                nc+=fixed;
                for(size_t j=0;j<raw.size();j++)if(raw[j]!=before[j])q[j]='I';
                if(junction_threshold){
                    auto cuts=spectrum->junctions(raw,junction_threshold);
                    nj+=cuts.size();
                    for(auto p:cuts)q[p]='!';
                }
            }
            bs+=raw.size();
            ns+=emit(raw,q,omp_get_thread_num());
        }
        if(savecache)for(auto&r:batch)cache_record(savecache,r.first,r.second);
        nr+=batch.size();
        corrected+=nc;
        junctioncuts+=nj;
        segments+=ns;
        bases+=bs;
        batch.clear();
    };
    cached_short(cache,[&](const string&s,const string&q){
        batch.push_back({
            s,q
        });
        if(batch.size()==8192)process();
    });
    if(!batch.empty())process();
    if(!seedfile.empty()){
        Mapped seeddata(seedfile);
        auto records=scan_packed(seeddata);
        for(auto&r:records){
            string s=unpack(seeddata.p+r.offset,r.len);
            for(size_t p=0;p<s.size();p+=60000-K){
                string fragment=s.substr(p,60000);
                if(fragment.size()<size_t(K))continue;
                batch.push_back({
                    move(fragment),string(min<size_t>(60000,s.size()-p),'I')
                });
                if(batch.size()==8192)process();
            }
        }
        if(!batch.empty())process();
    }
    for(int tid=0;tid<THREADS;tid++)for(int b=0;b<nb;b++){
        auto&v=pending[tid][b];
        if(!v.empty())fwrite(v.data(),1,v.size(),files[b]);
    }
    for(auto*f:files)fclose(f);
    if(savecache)fclose(savecache);
    logmsg("corrected "+to_string(corrected)+" short-read bases; split "+to_string(junctioncuts)+" suspect junctions");
    logmsg("partitioned "+to_string(nr)+" graph fragments, "+to_string(bases)+" bases into "+to_string(segments)+" segments");
}
static void sortevents(vector<Event>&e){
    // Independent chunk sorts followed by bounded-memory in-place merging.
    int nt=min<int>(THREADS,max<size_t>(1,e.size()/1000000));
#pragma omp parallel for num_threads(nt) schedule(static)
    for(int i=0;i<nt;i++){
        size_t a=e.size()*i/nt,b=e.size()*(i+1)/nt;
        sort(e.begin()+a,e.begin()+b,[](const Event&a,const Event&b){
            return a.key<b.key;
        });
    }
    for(int width=1;width<nt;width*=2)for(int a=0;a<nt;a+=2*width){
        int b=min(a+width,nt),c=min(a+2*width,nt);
        if(b<c)inplace_merge(e.begin()+e.size()*a/nt,e.begin()+e.size()*b/nt,e.begin()+e.size()*c/nt,[](const Event&a,const Event&b){
            return a.key<b.key;
        });
    }
}
static string stitch(const string&dir,int nb,uint64_t total){
    if(total>0x7ffffffeU)throw runtime_error("too many graph fragments");
    string all=dir+"/units.bin";
    FILE*f=fopen(all.c_str(),"wb");
    // Small offsets are relative to each group of 64 consecutive records.
    // Exception records retain a full offset, so long local unitigs remain valid.
    FlexArray<uint16_t>offsets(total,0,dir+"/offset-index.bin");
    FlexArray<uint64_t>bases((total+63)/64,0,dir+"/offset-bases.bin");
    unordered_map<uint32_t,uint64_t>wide_offsets;
    auto setoffset=[&](uint32_t id,uint64_t off){
        if(!(id&63))bases[id>>6]=off;
        uint64_t delta=off-bases[id>>6];
        if(delta<65535)offsets[id]=delta;
        else{
            offsets[id]=65535;
            wide_offsets[id]=off;
        }
    };
    auto getoffset=[&](uint32_t id){
        uint16_t delta=offsets[id];
        return delta==65535?wide_offsets.at(id):bases[id>>6]+delta;
    };
    FlexArray<uint8_t>masks(total,0,dir+"/mask-index.bin");
    auto getmask=[&](uint32_t end){
        return uint8_t((masks[end>>1]>>(4*(end&1)))&15);
    };
    auto addmask=[&](uint32_t end,uint8_t base){
        masks[end>>1]|=1<<(base+4*(end&1));
    };
    int parts=total>20000000?256:32;
    vector<FILE*>ef(parts);
    vector<vector<char>>eb(parts);
    for(int b=0;b<parts;b++){
        ef[b]=fopen((dir+"/e"+to_string(b)).c_str(),"wb");
        eb[b].resize(65536);
        setvbuf(ef[b],eb[b].data(),_IOFBF,eb[b].size());
    }
    uint64_t off=0;
    uint32_t id=0;
    auto event=[&](GCode arc,uint32_t end,int base){
        Event e{
            min(arc,grev(arc,K+1)),end,uint8_t(base)
        };
        FILE*g=ef[ghash(e.key)&(parts-1)];
        fwrite(&e,sizeof(e),1,g);
    };
    for(int b=0;b<nb;b++){
        string name=dir+"/u"+to_string(b);
        Mapped m(name);
        size_t p=0;
        while(p<m.n){
            UnitHeader h;
            memcpy(&h,m.p+p,sizeof(h));
            setoffset(id,off);
            size_t bytes=sizeof(h)+(h.len+3)/4;
            string s=unpack(m.p+p+sizeof(h),h.len);
            GCode x=gcode(s,0,K),y=gcode(s,s.size()-K,K);
            for(int base=0;base<4;base++){
                if(h.left&(1<<base))event((GCode(base)<<(2*K))|x,id*2,base);
                if(h.right&(1<<base))event((y<<2)|base,id*2+1,base);
            }
            fwrite(m.p+p,1,bytes,f);
            p+=bytes;
            off+=bytes;
            id++;
        }
        fs::remove(name);
    }
    fclose(f);
    for(auto*g:ef)fclose(g);
    if(id!=total)throw runtime_error("unitig count changed");
    logmsg("stitching "+to_string(total)+" partition paths at k="+to_string(K));
    string pairsfile=dir+"/joins.bin";
    FILE*pf=fopen(pairsfile.c_str(),"wb");
    struct Pair{
        uint32_t a,b;
    };
    for(int b=0;b<parts;b++){
        string name=dir+"/e"+to_string(b);
        FILE*g=fopen(name.c_str(),"rb");
        size_t n=fs::file_size(name)/sizeof(Event);
        vector<Event>events(n);
        if(n&&fread(events.data(),sizeof(Event),n,g)!=n)throw runtime_error("truncated endpoint partition");
        fclose(g);
        fs::remove(name);
        sortevents(events);
        for(size_t i=0;i<events.size();){
            size_t j=i+1;
            while(j<events.size()&&events[j].key==events[i].key)j++;
            if(j-i==2&&events[i].end!=events[i+1].end){
                auto&a=events[i];
                auto&c=events[i+1];
                addmask(a.end,a.base);
                addmask(c.end,c.base);
                Pair p{
                    a.end,c.end
                };
                fwrite(&p,sizeof(p),1,pf);
            }
            i=j;
        }
    }
    fclose(pf);
    offsets.release_pages();
    bases.release_pages();
    FlexArray<uint32_t>links(total*2,UINT32_MAX,dir+"/link-index.bin");
    pf=fopen(pairsfile.c_str(),"rb");
    Pair pair;
    while(fread(&pair,sizeof(pair),1,pf)==1)if(bits(getmask(pair.a))==1&&bits(getmask(pair.b))==1&&(pair.a>>1)!=(pair.b>>1)){
        links[pair.a]=pair.b;
        links[pair.b]=pair.a;
    }
    fclose(pf);
    fs::remove(pairsfile);
    Mapped m(all);
    FlexArray<uint64_t>visited((total+63)/64,0,dir+"/visit-index.bin");
    auto used=[&](uint32_t id){
        return (visited[id>>6]>>(id&63))&1;
    };
    auto mark=[&](uint32_t id){
        visited[id>>6]|=1ULL<<(id&63);
    };
    string out=dir+"/compact.bin";
    FILE*g=fopen(out.c_str(),"wb");
    uint64_t nout=0,isolated=0,badlinks=0;
    auto trace=[&](uint32_t end){
        string seq;
        uint64_t n=0;
        double cov=0;
        uint8_t left=0,right=0;
        while(true){
            uint32_t id=end>>1;
            bool rev=end&1;
            if(used(id))break;
            uint64_t pos=getoffset(id);
            UnitHeader h;
            memcpy(&h,m.p+pos,sizeof(h));
            string s=unpack(m.p+pos+sizeof(h),h.len);
            if(rev)s=rc(move(s));
            if(seq.empty()){
                seq=move(s);
                left=rev?cmask(getmask(id*2+1)):getmask(id*2);
            }else{
                if(seq.compare(seq.size()-(K-1),K-1,s,0,K-1)!=0){
                    badlinks++;
                    break;
                }
                seq+=s.substr(K-1);
            }
            mark(id);
            cov+=double(h.cov)*(h.len-K+1);
            n+=h.len-K+1;
            right=rev?cmask(getmask(id*2)):getmask(id*2+1);
            uint32_t next=links[end^1];
            if(next==UINT32_MAX||used(next>>1))break;
            end=next;
        }
        if(!seq.empty()){
            if(seq.size()>=500||left||right){
                writeunit(g,seq,cov/max<uint64_t>(n,1),left,right);
                nout++;
            }else isolated++;
        }
    };
    for(uint32_t i=0;i<total;i++)if(!used(i)){
        if(links[2*i]==UINT32_MAX)trace(2*i);
        else if(links[2*i+1]==UINT32_MAX)trace(2*i+1);
    }
    for(uint32_t i=0;i<total;i++)if(!used(i))trace(2*i);
    fclose(g);
    fs::remove(all);
    logmsg("compacted to "+to_string(nout)+" graph paths; discarded "+to_string(isolated)+" short isolated paths; inconsistent joins "+to_string(badlinks));
    return out;
}
#pragma pack(push,1)
struct End {
    GCode key;
    uint32_t end;
    bool operator<(const End&o)const{
        return key<o.key;
    }
};
#pragma pack(pop)
static void linkunits(vector<Unit>&u){
    vector<End>ends;
    ends.reserve(u.size()*2);
    for(uint32_t i=0;i<u.size();i++)for(int side=0;side<2;side++){
        GCode x=gcode(u[i].seq,side?u[i].seq.size()-K:0,K);
        ends.push_back({
            min(x,grev(x,K)),2*i+(uint32_t)side
        });
    }
    sort(ends.begin(),ends.end());
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,256)
    for(size_t i=0;i<u.size();i++)for(int side=0;side<2;side++){
        GCode x=gcode(u[i].seq,side?u[i].seq.size()-K:0,K);
        uint8_t mask=side?u[i].right:u[i].left;
        if(!side){
            x=grev(x,K);
            mask=cmask(mask);
        }
        for(int b=0;b<4;b++)if(mask&(1<<b)){
            GCode y=((x<<2)|b)&KMASK,ry=grev(y,K),key=min(y,ry);
            auto it=lower_bound(ends.begin(),ends.end(),End{
                key,0
            });
            for(;it!=ends.end()&&it->key==key;it++){
                uint32_t id=it->end>>1;
                int s=it->end&1;
                GCode z=gcode(u[id].seq,s?u[id].seq.size()-K:0,K);
                if(s)z=grev(z,K);
                if(z==y&&id!=i){
                    u[i].adj[side].push_back(it->end);
                    break;
                }
            }
        }
        sort(u[i].adj[side].begin(),u[i].adj[side].end());
        u[i].adj[side].erase(unique(u[i].adj[side].begin(),u[i].adj[side].end()),u[i].adj[side].end());
    }
    uint64_t linksbefore=0;
    for(auto &x:u)linksbefore+=x.adj[0].size()+x.adj[1].size();
    // Retain only reciprocal observed transitions.
    for(uint32_t i=0;i<u.size();i++)for(int s=0;s<2;s++){
        auto&v=u[i].adj[s];
        v.erase(remove_if(v.begin(),v.end(),[&](uint32_t e){
            auto&w=u[e>>1].adj[e&1];
            return find(w.begin(),w.end(),2*i+s)==w.end();
        }),v.end());
    }
    uint64_t linksafter=0;
    for(auto &x:u)linksafter+=x.adj[0].size()+x.adj[1].size();
    logmsg("graph links "+to_string(linksbefore)+" before and "+to_string(linksafter)+" after reciprocal check");
}
static int deg(const vector<Unit>&u,uint32_t end){
    int d=0;
    for(uint32_t v:u[end>>1].adj[end&1])if(!u[v>>1].dead)d++;
    return d;
}
static uint32_t only(const vector<Unit>&u,uint32_t end){
    for(uint32_t v:u[end>>1].adj[end&1])if(!u[v>>1].dead)return v;
    return UINT32_MAX;
}
static int small_edit(const string&a,const string&b,int limit){
    if(abs((int)a.size()-(int)b.size())>limit)return limit+1;
    if(a.size()==b.size()){
        int d=0;
        for(size_t i=0;i<a.size();i++)d+=a[i]!=b[i];
        if(d<=limit)return d;
    }
    vector<int>prev(b.size()+1),cur(b.size()+1,limit+1);
    iota(prev.begin(),prev.end(),0);
    for(int i=1;i<=(int)a.size();i++){
        fill(cur.begin(),cur.end(),limit+1);
        if(i<=limit)cur[0]=i;
        for(int j=max(1,i-limit);j<=min((int)b.size(),i+limit);j++)cur[j]=min(prev[j-1]+(a[i-1]!=b[j-1]),min(prev[j]+1,cur[j-1]+1));
        prev.swap(cur);
    }
    return prev[b.size()];
}
static uint64_t complex_bubbles(vector<Unit>&u){
    uint64_t popped=0,candidates=0;
    for(uint32_t id=0;id<u.size();id++)if(!u[id].dead)for(int side=0;side<2;side++){
        uint32_t origin=2*id+side;
        int degree=deg(u,origin);
        if(degree<2||degree>4)continue;
        vector<uint32_t>front,done;
        for(uint32_t e:u[id].adj[side])if(!u[e>>1].dead)front.push_back(e);
        bool bad=false;
        size_t budget=0;
        while(front.size()>1&&done.size()<80){
            int ready=-1;
            for(int j=0;j<(int)front.size();j++){
                uint32_t e=front[j];
                bool yes=true;
                for(uint32_t p:u[e>>1].adj[e&1])if(!u[p>>1].dead&&p!=origin&&find(done.begin(),done.end(),p^1)==done.end()){
                    yes=false;
                    break;
                }
                if(yes){
                    ready=j;
                    break;
                }
            }
            if(ready<0){
                bad=true;
                break;
            }
            uint32_t e=front[ready];
            front.erase(front.begin()+ready);
            if((e>>1)==id||find(done.begin(),done.end(),e)!=done.end()||deg(u,e^1)==0){
                bad=true;
                break;
            }
            done.push_back(e);
            budget+=u[e>>1].seq.size()-K+1;
            if(budget>1800){
                bad=true;
                break;
            }
            for(uint32_t n:u[e>>1].adj[(e&1)^1])if(!u[n>>1].dead){
                if((n>>1)==id||find(done.begin(),done.end(),n)!=done.end()||find(done.begin(),done.end(),n^1)!=done.end()){
                    bad=true;
                    break;
                }
                if(find(front.begin(),front.end(),n)==front.end())front.push_back(n);
            }
            if(bad)break;
        }
        if(bad||front.size()!=1||done.empty())continue;
        uint32_t dest=front[0];
        candidates++;
        struct Path{
            vector<uint32_t>nodes;
            string seq;
            double cov=0;
        };
        vector<Path>paths;
        vector<uint32_t>current;
        string seq;
        double cov=0;
        auto dfs=[&](auto&&self,uint32_t e)->void{
            if(paths.size()>16)return;
            if(e==dest){
                Path p;
                p.nodes=current;
                p.seq=seq;
                p.cov=seq.empty()?0:cov/seq.size();
                paths.push_back(move(p));
                return;
            }
            if(find(done.begin(),done.end(),e)==done.end()||current.size()>80)return;
            string s=(e&1)?rc(u[e>>1].seq):u[e>>1].seq;
            string add=s.substr(K-1);
            if(seq.size()+add.size()>600)return;
            size_t len=seq.size();
            double old=cov;
            seq+=add;
            cov+=u[e>>1].cov*add.size();
            current.push_back(e>>1);
            for(auto next:u[e>>1].adj[(e&1)^1])if(!u[next>>1].dead)self(self,next);
            current.pop_back();
            seq.resize(len);
            cov=old;
        };
        for(auto e:u[id].adj[side])if(!u[e>>1].dead)dfs(dfs,e);
        if(paths.size()<2||paths.size()>16)continue;
        size_t best=0;
        for(size_t i=1;i<paths.size();i++)if(paths[i].cov>paths[best].cov)best=i;
        auto&keep=paths[best];
        if(keep.seq.empty())continue;
        bool similar=true;
        for(size_t i=0;i<paths.size();i++)if(i!=best){
            auto&p=paths[i];
            int limit=max<int>(3,keep.seq.size()/20);
            if(small_edit(keep.seq,p.seq,limit)>limit){
                similar=false;
                break;
            }
            if(p.cov>3.5&&p.cov>keep.cov*.55){
                similar=false;
                break;
            }
        }
        if(!similar)continue;
        bool changed=false;
        for(uint32_t e:done)if(find(keep.nodes.begin(),keep.nodes.end(),e>>1)==keep.nodes.end()){
            u[e>>1].dead=true;
            changed=true;
        }
        if(changed)popped++;
    }
    logmsg("complex bubble scan: "+to_string(candidates)+" candidates, "+to_string(popped)+" resolved");
    return popped;
}
static uint64_t prune_crosslinks(vector<Unit>&u){
    uint64_t count=0;
    for(int pass=0;pass<2;pass++)for(uint32_t i=0;i<u.size();i++)if(!u[i].dead&&u[i].cov<=2.2&&u[i].seq.size()-K+1<=size_t(2*K)&&deg(u,2*i)==1&&deg(u,2*i+1)==1){
        uint32_t a=only(u,2*i),b=only(u,2*i+1);
        double threshold=max(3.,u[i].cov*1.5);
        if(deg(u,a)>=2&&deg(u,b)>=2&&u[a>>1].cov>=threshold&&u[b>>1].cov>=threshold){
            u[i].dead=true;
            count++;
        }
    }
    return count;
}
static void cleangraph(vector<Unit>&u){
    uint64_t removed=0,bubbles=0;
    if(!getenv("RILL_NO_CROSSLINK"))logmsg("pruned cross-links "+to_string(prune_crosslinks(u)));
    for(int iter=0;iter<6;iter++){
        vector<uint32_t>del;
        for(uint32_t i=0;i<u.size();i++)if(!u[i].dead){
            for(int s=0;s<2;s++)if(deg(u,2*i+s)==0&&deg(u,2*i+(1-s))==1){
                vector<uint32_t>path;
                uint32_t cur=2*i+s;
                size_t len=0;
                double cv=0;
                while(true){
                    uint32_t id=cur>>1;
                    path.push_back(id);
                    len+=u[id].seq.size()-(K-1);
                    cv+=u[id].cov*(u[id].seq.size()-(K-1));
                    if(len>300||deg(u,cur^1)!=1)break;
                    uint32_t nxt=only(u,cur^1);
                    if(deg(u,nxt)>1){
                        double avg=cv/max<size_t>(1,len);
                        if(avg<5.0||avg<u[nxt>>1].cov*.6)del.insert(del.end(),path.begin(),path.end());
                        break;
                    }
                    if(deg(u,nxt)!=1||find(path.begin(),path.end(),nxt>>1)!=path.end())break;
                    cur=nxt;
                }
            }
        }
        for(auto id:del)if(!u[id].dead){
            u[id].dead=true;
            removed++;
        }
        if(del.empty())break;
    }
    // Small, near-identical alternatives are sequencing-error bubbles.
    for(int iter=0;iter<3;iter++){
        bool changed=false;
        for(uint32_t i=0;i<u.size();i++)if(!u[i].dead)for(int side=0;side<2;side++)if(deg(u,2*i+side)>=2){
            struct Branch{
                vector<uint32_t>nodes;
                string seq;
                uint32_t dest=UINT32_MAX;
                double cov=0;
            };
            vector<Branch>bs;
            for(uint32_t next:u[i].adj[side])if(!u[next>>1].dead){
                Branch p;
                uint32_t cur=next;
                size_t ln=0;
                for(int step=0;step<50;step++){
                    if(deg(u,cur)!=1){
                        p.dest=cur;
                        break;
                    }
                    uint32_t id=cur>>1;
                    if(id==i||find(p.nodes.begin(),p.nodes.end(),id)!=p.nodes.end())break;
                    p.nodes.push_back(id);
                    string s=(cur&1)?rc(u[id].seq):u[id].seq;
                    p.seq+=s.substr(K-1);
                    p.cov+=u[id].cov*(s.size()-K+1);
                    ln+=s.size()-K+1;
                    if(ln>300||deg(u,cur^1)!=1)break;
                    cur=only(u,cur^1);
                }
                if(ln)p.cov/=ln;
                bs.push_back(move(p));
            }
            for(size_t a=0;a<bs.size();a++)for(size_t b=a+1;b<bs.size();b++)if(bs[a].dest!=UINT32_MAX&&bs[a].dest==bs[b].dest&&!bs[a].nodes.empty()&&!bs[b].nodes.empty()){
                auto&x=bs[a];
                auto&y=bs[b];
                if(x.seq.size()!=y.seq.size()||x.seq.size()>300)continue;
                int diff=0;
                for(size_t z=0;z<x.seq.size();z++)diff+=x.seq[z]!=y.seq[z];
                if(diff>max<int>(2,x.seq.size()/30))continue;
                Branch*weak=x.cov<y.cov?&x:&y;
                Branch*strong=weak==&x?&y:&x;
                if(weak->cov>5.0&&weak->cov>strong->cov*.6)continue;
                for(uint32_t id:weak->nodes)u[id].dead=true;
                bubbles++;
                changed=true;
            }
        }
        if(!changed)break;
    }
    if(!getenv("RILL_NO_COMPLEX"))for(int pass=0;pass<4;pass++)if(!complex_bubbles(u))break;
    if(!getenv("RILL_NO_CROSSLINK"))logmsg("pruned remaining cross-links "+to_string(prune_crosslinks(u)));
    map<pair<int,int>,uint64_t> ds;
    uint64_t tips=0,tipcov=0,tiplen=0;
    for(uint32_t i=0;i<u.size();i++)if(!u[i].dead){
        int a=deg(u,2*i),b=deg(u,2*i+1);
        ds[{
            min(a,b),max(a,b)
        }]++;
        if(min(a,b)==0&&max(a,b)==1){
            tips++;
            tipcov+=u[i].cov*10;
            tiplen+=u[i].seq.size();
        }
    }
    for(auto &v:ds)logmsg("degree "+to_string(v.first.first)+","+to_string(v.first.second)+" = "+to_string(v.second));
    if(tips)logmsg("remaining tips "+to_string(tips)+" mean length "+to_string(tiplen/tips)+" cov "+to_string(tipcov/double(tips)/10));
    logmsg("removed "+to_string(removed)+" tip paths and "+to_string(bubbles)+" small bubbles");
}
static void dumpgraph(const vector<Unit>&u){
    if(!getenv("RILL_DEBUG_GRAPH"))return;
    ofstream f("graph-debug.txt");
    int count=0;
    for(uint32_t i=0;i<u.size()&&count<300;i++)if(!u[i].dead)for(int side=0;side<2;side++)if(deg(u,2*i+side)==2){
        f<<"fork "<<i<<" "<<side<<" cov="<<u[i].cov<<" seq="<<u[i].seq<<"\n";
        for(uint32_t e:u[i].adj[side])if(!u[e>>1].dead){
            for(int step=0;step<12;step++){
                f<<" -> "<<(e>>1)<<" cov="<<u[e>>1].cov<<" deg="<<deg(u,e)<<","<<deg(u,e^1)<<" seq="<<((e&1)?rc(u[e>>1].seq):u[e>>1].seq)<<"\n";
                if(deg(u,e)!=1||deg(u,e^1)!=1)break;
                e=only(u,e^1);
            }
            f<<"\n";
        }
        count++;
    }
}
#include "threading.hpp"
static vector<string> extract(vector<Unit>&u){
    vector<string>out;
    vector<uint8_t>seen(u.size(),0);
    auto walk=[&](uint32_t cur){
        string s;
        while(true){
            uint32_t id=cur>>1;
            if(u[id].dead||seen[id])break;
            seen[id]=1;
            string t=move(u[id].seq);
            if(cur&1)t=rc(move(t));
            if(s.empty())s=move(t);
            else s+=t.substr(K-1);
            if(deg(u,cur^1)!=1)break;
            uint32_t n=only(u,cur^1);
            if(deg(u,n)!=1||seen[n>>1])break;
            cur=n;
        }
        if(s.size()>=500)out.push_back(move(s));
    };
    for(uint32_t i=0;i<u.size();i++)if(!u[i].dead&&!seen[i]){
        if(deg(u,2*i)!=1)walk(2*i);
        else if(deg(u,2*i+1)!=1)walk(2*i+1);
        else{
            uint32_t p=only(u,2*i),n=only(u,2*i+1);
            if(deg(u,p)!=1)walk(2*i);
            else if(deg(u,n)!=1)walk(2*i+1);
        }
    }
    for(uint32_t i=0;i<u.size();i++)if(!u[i].dead&&!seen[i])walk(2*i);
    return out;
}
static vector<string> shortassemble(const vector<Input>&inputs,const string&dir){
    int nb=64;
    uint64_t bytes=0;
    for(auto&i:inputs)if(i.tech=="illumina")bytes+=fs::file_size(i.path);
    if(bytes>2000000000ULL)nb=256;
    if(bytes>10000000000ULL)nb=1024;
    if(bytes>20000000000ULL)nb=2048;
    if(getenv("RILL_PARTS"))nb=atoi(getenv("RILL_PARTS"));
    struct rlimit lim;
    getrlimit(RLIMIT_NOFILE,&lim);
    while(nb+64>lim.rlim_cur&&nb>8)nb/=2;
    string raw=dir+"/short.reads",corrected=dir+"/short.corrected";
    if(getenv("RILL_INPUT_CACHE"))fs::copy_file(getenv("RILL_INPUT_CACHE"),raw,fs::copy_options::overwrite_existing);
    else prepare_short(inputs,raw,dir+"/short.pairs");
    vector<int>levels=(getenv("RILL_K")||getenv("RILL_SINGLE"))?vector<int>{
        K
    }
    :vector<int>{
        21,31,51,63
    };
    if(getenv("RILL_KS")){
        levels.clear();
        istringstream ks(getenv("RILL_KS"));
        string word;
        while(getline(ks,word,',')){
            int val=stoi(word);
            if(val<17||val>63||val%2==0)throw runtime_error("invalid k in RILL_KS");
            levels.push_back(val);
        }
        if(levels.empty())throw runtime_error("empty RILL_KS");
    }
    string seeds;
    vector<string>result;
    for(size_t stage=0;stage<levels.size();stage++){
        K=levels[stage];
        KMASK=(GCode(1)<<(2*K))-1;
        logmsg("short-read graph pass k="+to_string(K));
        partitions(inputs,dir,nb,stage?corrected:raw,!stage&&!getenv("RILL_INPUT_CACHE"),seeds,stage?"":corrected);
        if(!stage){
            fs::remove(raw);
            if(getenv("RILL_OUTPUT_CACHE"))fs::copy_file(corrected,getenv("RILL_OUTPUT_CACHE"),fs::copy_options::overwrite_existing);
        }
        int workers=THREADS;
        TABLE_LIMIT=getenv("RILL_TABLE_BUDGET_MB")?min<uint64_t>(8ULL<<30,max<uint64_t>(1,strtoull(getenv("RILL_TABLE_BUDGET_MB"),nullptr,10))<<20):(8ULL<<30);
        vector<uint64_t>counts(nb);
        vector<int>pending(nb);
        iota(pending.begin(),pending.end(),0);
        while(!pending.empty()){
            logmsg("counting "+to_string(pending.size())+" partitions with "+to_string(workers)+" workers");
            vector<uint8_t>retry(pending.size(),0),retired(workers,0);
            vector<string>errors(pending.size());
#pragma omp parallel for num_threads(workers) schedule(dynamic,1)
            for(size_t j=0;j<pending.size();j++){
                int tid=omp_get_thread_num(),i=pending[j];
                if(retired[tid]){
                    retry[j]=1;
                    continue;
                }
                try{
                    counts[i]=bucketgraph(dir+"/p"+to_string(i),dir+"/u"+to_string(i));
                    fs::remove(dir+"/p"+to_string(i));
                } catch(const TableBudgetExceeded&){
                    retry[j]=1;
                    retired[tid]=1;
                } catch(const bad_alloc&){
                    retry[j]=1;
                    retired[tid]=1;
                } catch(const exception&e){
                    errors[j]=e.what();
                    retired[tid]=1;
                }
            }
            if(TABLE_BYTES.load())throw runtime_error("graph table accounting did not return to zero");
            vector<int>next;
            for(size_t j=0;j<pending.size();j++){
                if(!errors[j].empty())throw runtime_error(errors[j]);
                if(retry[j])next.push_back(pending[j]);
            }
            pending.swap(next);
            if(!pending.empty()){
                if(workers>1)workers=max(1,workers/2);
                else if(TABLE_LIMIT<(12ULL<<30))TABLE_LIMIT=12ULL<<30;
                else throw runtime_error("a graph partition exceeds the table memory budget");
                logmsg("retrying deferred partitions under the memory budget");
            }
        }
        string p=stitch(dir,nb,accumulate(counts.begin(),counts.end(),uint64_t(0)));
        {
            auto u=loadunits(p);
            fs::remove(p);
            linkunits(u);
            cleangraph(u);
            if(!getenv("RILL_NO_THREADING"))thread_repeats(u,corrected,dir+"/short.pairs");
            dumpgraph(u);
            for(auto&v:u)if(v.dead)string().swap(v.seq);
            result=extract(u);
        }
        logmsg("pass contigs "+to_string(result.size()));
        if(!seeds.empty())fs::remove(seeds);
        if(stage+1<levels.size()){
            seeds=dir+"/seed-"+to_string(stage)+".bin";
            archive_contigs(seeds,result,false);
        }
    }
    fs::remove(corrected);
    return result;
}
static void output_fasta(const string&archive,const string&path,double dedup_threshold){
    Mapped m(archive);
    auto records=scan_packed(m);
    vector<uint32_t>order(records.size());
    iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){
        return records[a].len>records[b].len||(records[a].len==records[b].len&&a<b);
    });
    uint64_t inputbases=0;
    for(auto&r:records)inputbases+=r.len;
    unordered_map<uint64_t,vector<uint32_t>>sparse_seen;
    vector<uint64_t>keys;
    uint64_t hmask=0;
    int spacing=16;
    if(dedup_threshold>0){
        while(inputbases/spacing>50000000)spacing*=2;
        size_t cap=1024;
        while(cap<2*(inputbases/spacing+records.size()*2+1))cap*=2;
        keys.resize(cap,0);
        hmask=cap-1;
    }
    auto contains=[&](uint64_t key){
        size_t p=mix64(key)&hmask;
        while(keys[p]&&keys[p]!=key+1)p=(p+1)&hmask;
        return keys[p]!=0;
    };
    auto insert=[&](uint64_t key){
        size_t p=mix64(key)&hmask;
        while(keys[p]&&keys[p]!=key+1)p=(p+1)&hmask;
        keys[p]=key+1;
    };
    fs::path parent=fs::path(path).parent_path();
    if(!parent.empty())fs::create_directories(parent);
    FILE*f=fopen(path.c_str(),"wb");
    if(!f)throw runtime_error("cannot create FASTA");
    vector<char>obuf(1<<20);
    setvbuf(f,obuf.data(),_IOFBF,obuf.size());
    uint64_t total=0,count=0,discarded=0;
    vector<uint32_t>lengths;
    for(uint32_t id:order){
        auto&r=records[id];
        if(r.len<500)continue;
        string s=unpack(m.p+r.offset,r.len);
        vector<uint64_t>seeds;
        bool duplicate=false;
        if(dedup_threshold>0){
            uint64_t x=0,y=0,km=(1ULL<<42)-1;
            vector<int>all((s.size()+1999)/2000,0),hit(all.size(),0);
            int n=0,h=0;
            for(size_t p=0;p<s.size();p++){
                int b=base(s[p]);
                x=((x<<2)|b)&km;
                y=(y>>2)|(uint64_t(3-b)<<40);
                if(p<20)continue;
                uint64_t key=min(x,y);
                if(mix64(key)&(spacing-1))continue;
                seeds.push_back(key);
                all[p/2000]++;
                n++;
                if(contains(key)){
                    hit[p/2000]++;
                    h++;
                }
            }
            duplicate=n>=min<int>(8,max<int>(3,s.size()/(spacing*3)))&&h>=n*dedup_threshold;
            for(size_t w=0;w<all.size()&&duplicate;w++)if(all[w]>=4&&hit[w]<all[w]*(dedup_threshold-.06))duplicate=false;
        }
        if(dedup_threshold>0&&seeds.size()<3){
            uint64_t forward=1469598103934665603ULL,backward=forward;
            for(size_t p=0;p<s.size();p++){
                forward=(forward^base(s[p]))*1099511628211ULL;
                backward=(backward^(3-base(s[s.size()-1-p])))*1099511628211ULL;
            }
            auto&previous=sparse_seen[min(forward,backward)^mix64(s.size())];
            for(uint32_t other:previous){
                auto&t=records[other];
                if(t.len==s.size()){
                    string prior=unpack(m.p+t.offset,t.len);
                    if(prior==s||prior==rc(s)){
                        duplicate=true;
                        break;
                    }
                }
            }
            if(!duplicate)previous.push_back(id);
        }
        if(duplicate){
            discarded++;
            continue;
        }
        if(dedup_threshold>0)for(auto key:seeds)insert(key);
        count++;
        total+=s.size();
        lengths.push_back(s.size());
        fprintf(f,">rillweave_%llu length=%zu\n",(unsigned long long)count,s.size());
        for(size_t p=0;p<s.size();p+=80){
            fwrite(s.data()+p,1,min<size_t>(80,s.size()-p),f);
            fputc('\n',f);
        }
    }
    if(fclose(f))throw runtime_error("failed to finish FASTA");
    if(!total)throw runtime_error("no contigs of at least 500 bases could be assembled");
    uint64_t sum=0,n50=0;
    for(auto n:lengths){
        sum+=n;
        if(sum>=total/2){
            n50=n;
            break;
        }
    }
    logmsg("wrote "+to_string(count)+" contigs, "+to_string(total)+" bases, N50 "+to_string(n50)+"; removed "+to_string(discarded)+" redundant paths");
}
#include "longread.hpp"
int main(int argc,char**argv){
    try{
        if(argc!=5)throw runtime_error("usage: weave manifest out threads unpack.py");
        if(getenv("RILL_K")){
            K=atoi(getenv("RILL_K"));
            if(K<17||K>63||K%2==0)throw runtime_error("RILL_K must be odd and between 17 and 63");
            KMASK=(GCode(1)<<(2*K))-1;
        }
        if(getenv("RILL_BRANCH_RATIO"))BRANCH_RATIO=atof(getenv("RILL_BRANCH_RATIO"));
        if(getenv("RILL_BRANCH_MIN"))BRANCH_MIN=atoi(getenv("RILL_BRANCH_MIN"));
        if(getenv("RILL_MIN_COUNT"))MINCOUNT=max(1,atoi(getenv("RILL_MIN_COUNT")));
        THREADS=max(1,atoi(argv[3]));
        omp_set_num_threads(THREADS);
        struct rlimit fdlimit;
        if(!getrlimit(RLIMIT_NOFILE,&fdlimit)&&fdlimit.rlim_cur<8192){
            fdlimit.rlim_cur=min<rlim_t>(fdlimit.rlim_max,8192);
            setrlimit(RLIMIT_NOFILE,&fdlimit);
        }
        UNPACK=argv[4];
        auto ins=manifest(argv[1]);
        string dir="rillweave-work-"+to_string(getpid());
        fs::create_directories(dir);
        bool sh=false,lo=false;
        for(auto&i:ins){
            sh|=i.tech=="illumina";
            lo|=i.tech!="illumina";
        }
        string archive=dir+"/short-final.bin";
        if(sh){
            auto ctg=shortassemble(ins,dir);
            archive_contigs(archive,ctg);
        }
        if(lo){
            vector<Input>hifi,ont_inputs;
            for(auto&i:ins){
                if(i.tech=="hifi")hifi.push_back(i);
                if(i.tech=="ont")ont_inputs.push_back(i);
            }
            string longfile;
            if(!hifi.empty()&&!ont_inputs.empty()){
                fs::create_directories(dir+"/hifi");
                fs::create_directories(dir+"/ont");
                longfile=longassemble(hifi,dir+"/hifi");
                string other=longassemble(ont_inputs,dir+"/ont");
                {
                    Mapped data(other);
                    FILE*f=fopen(longfile.c_str(),"ab");
                    if(!f)throw runtime_error("cannot combine long-read technologies");
                    if(data.n)fwrite(data.p,1,data.n,f);
                    fclose(f);
                }
                fs::remove(other);
            }else longfile=longassemble(ins,dir);
            if(sh){
                Mapped shortdata(archive);
                FILE*f=fopen(longfile.c_str(),"ab");
                if(!f)throw runtime_error("cannot combine contigs");
                if(shortdata.n)fwrite(shortdata.p,1,shortdata.n,f);
                fclose(f);
                fs::remove(archive);
            }
            archive=longfile;
        }
        bool ont=false,hifi_present=false;
        for(auto&i:ins){
            ont|=i.tech=="ont";
            hifi_present|=i.tech=="hifi";
        }
        if(int(sh)+int(ont)+int(hifi_present)>1){
            logmsg("reconciling mixed-library contigs with the accurate overlap profile");
            for(int round=0;round<2;round++){
                string next=dir+"/mixed-"+to_string(round)+".bin";
                uint64_t before,after;
                {
                    LRStore combined;
                    combined.cleanup=true;
                    combined.load_contig_file(archive);
                    before=combined.meta.size();
                    after=lr_layout(combined,false,next);
                }
                fs::remove(archive);
                archive=next;
                if(after==before)break;
            }
        }
        output_fasta(archive,argv[2],lo?(sh?.90:ont?.90:.98):0);
        fs::remove_all(dir);
        return 0;
    }catch(const exception&e){
        cerr<<"RillWeave error: "<<e.what()<<'\n';
        return 1;
    }
}

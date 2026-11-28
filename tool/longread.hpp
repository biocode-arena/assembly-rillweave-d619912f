// Sparse exact-seed overlap graph and anchored local consensus.
struct LRMeta {
    uint64_t offset;
    uint32_t len;
    uint8_t tech;
};
struct LRSeed {
    uint64_t key;
    uint32_t read,pos;
};
struct LRAnchor {
    uint32_t target;
    int32_t diag,q,t;
};
struct LROverlap {
    uint32_t target;
    bool rev;
    int32_t diag;
    uint32_t overlap,cutq,cutt;
    float identity;
    vector<pair<int,int>> anchors;
};
struct LRLink {
    uint32_t other=UINT32_MAX,herecut=0,therecut=0;
    float score=0;
};
struct LRStore {
    vector<LRMeta> meta;
    vector<LRSeed> seeds;
    unique_ptr<Mapped> data;
    vector<uint64_t> prefix;
    int k=21;
    uint64_t stride=64;
    bool ont=false,cleanup=false;
    string file;
    void load(const vector<Input>&inputs,const string&dir){
        for(auto&i:inputs)ont|=i.tech=="ont";
        if(ont){
            k=15;
            stride=32;
        }else if(getenv("RILL_HIFI_K")){
            k=atoi(getenv("RILL_HIFI_K"));
            if(k<13||k>31)throw runtime_error("invalid HiFi seed length");
        }
        if(getenv("RILL_SEED_SPACING")){
            stride=strtoull(getenv("RILL_SEED_SPACING"),nullptr,10);
            if(stride<8||stride>65536||(stride&(stride-1)))throw runtime_error("seed spacing must be a power of two from 8 to 65536");
        }
        file=dir+"/long-reads.bin";
        FILE*f=fopen(file.c_str(),"wb");
        uint64_t off=0,bases=0;
        for(auto&i:inputs)if(i.tech!="illumina")readfastq(i,[&](const string&raw,const string&q){
            size_t a=0;
            while(a<raw.size()){
                while(a<raw.size()&&base(raw[a])<0)a++;
                size_t z=a;
                while(z<raw.size()&&base(raw[z])>=0)z++;
                if(z-a>=500){
                    string s=raw.substr(a,z-a);
                    uint32_t id=meta.size();
                    auto packed=pack(s);
                    fwrite(packed.data(),1,packed.size(),f);
                    meta.push_back({
                        off,(uint32_t)s.size(),uint8_t(i.tech=="ont")
                    });
                    off+=packed.size();
                    bases+=s.size();
                    auto local=local_seeds(s,id);
                    seeds.insert(seeds.end(),local.begin(),local.end());
                    if(seeds.size()>100000000){
                        stride*=2;
                        seeds.erase(remove_if(seeds.begin(),seeds.end(),[&](const LRSeed&s){
                            return mix64(s.key)&(stride-1);
                        }),seeds.end());
                        logmsg("thinned long-read seeds to spacing "+to_string(stride));
                    }
                }
                a=z+1;
            }
        });
        fclose(f);
        data=make_unique<Mapped>(file);
        logmsg("stored "+to_string(meta.size())+" long reads, "+to_string(bases)+" bases, "+to_string(seeds.size())+" seeds");
        index();
    }
    void index(){
        int nt=min<int>(THREADS,max<size_t>(1,seeds.size()/500000));
        auto cmp=[](const LRSeed&a,const LRSeed&b){
            return a.key<b.key||(a.key==b.key&&(a.read<b.read||(a.read==b.read&&a.pos<b.pos)));
        };
#pragma omp parallel for num_threads(nt) schedule(static)
        for(int i=0;i<nt;i++)sort(seeds.begin()+seeds.size()*i/nt,seeds.begin()+seeds.size()*(i+1)/nt,cmp);
        for(int w=1;w<nt;w*=2)for(int a=0;a<nt;a+=2*w){
            int b=min(a+w,nt),c=min(a+2*w,nt);
            if(b<c)inplace_merge(seeds.begin()+seeds.size()*a/nt,seeds.begin()+seeds.size()*b/nt,seeds.begin()+seeds.size()*c/nt,cmp);
        }
        // Cap coverage per seed by a consistent hash of read identity. This keeps
        // high-copy small replicons usable while bounding repetitive seed work.
        size_t written=0;
        uint64_t removed=0;
        for(size_t a=0;a<seeds.size();){
            size_t b=a+1;
            while(b<seeds.size()&&seeds[b].key==seeds[a].key)b++;
            vector<uint64_t>hashes;
            for(size_t p=a;p<b;){
                size_t z=p+1;
                while(z<b&&seeds[z].read==seeds[p].read)z++;
                if(z-p<=3)hashes.push_back(mix64(seeds[p].read));
                p=z;
            }
            uint64_t cutoff=UINT64_MAX;
            if(hashes.size()>200){
                nth_element(hashes.begin(),hashes.begin()+199,hashes.end());
                cutoff=hashes[199];
            }
            for(size_t p=a;p<b;){
                size_t z=p+1;
                while(z<b&&seeds[z].read==seeds[p].read)z++;
                if(z-p<=3&&mix64(seeds[p].read)<=cutoff){
                    for(size_t j=p;j<z;j++)seeds[written++]=seeds[j];
                }else removed+=z-p;
                p=z;
            }
            a=b;
        }
        seeds.resize(written);
        if(removed)logmsg("normalized repetitive seeds: "+to_string(removed)+" occurrences removed");
        prefix.resize(65537);
        size_t j=0;
        for(int x=0;x<=65536;x++){
            while(j<seeds.size()&&(seeds[j].key>>(2*k-16))<(uint64_t)x)j++;
            prefix[x]=j;
        }
        logmsg("long-read seed index ready");
    }
    void load_contig_file(const string&path){
        k=(!ont&&getenv("RILL_HIFI_K"))?atoi(getenv("RILL_HIFI_K")):(ont?17:21);
        stride=64;
        file=path;
        data=make_unique<Mapped>(file);
        auto records=scan_packed(*data);
        for(uint32_t i=0;i<records.size();i++){
            auto&r=records[i];
            meta.push_back({
                r.offset,r.len,uint8_t(ont)
            });
            string s=unpack(data->p+r.offset,r.len);
            auto local=local_seeds(s,i);
            seeds.insert(seeds.end(),local.begin(),local.end());
            if(seeds.size()>100000000){
                stride*=2;
                seeds.erase(remove_if(seeds.begin(),seeds.end(),[&](const LRSeed&s){
                    return mix64(s.key)&(stride-1);
                }),seeds.end());
            }
        }
        index();
    }
    template<class F>void eachseed(const string&s,F fn)const{
        uint64_t x=0,y=0,mask=(1ULL<<(2*k))-1;
        int valid=0;
        for(int p=0;p<(int)s.size();p++){
            int v=base(s[p]);
            if(v<0){
                x=y=0;
                valid=0;
                continue;
            }
            x=((x<<2)|v)&mask;
            y=(y>>2)|(uint64_t(3-v)<<(2*(k-1)));
            if(++valid>=k){
                uint64_t key=min(x,y);
                if(!((key^(key>>4))&((1ULL<<(2*(k-2)))-1))||!((key^(key>>6))&((1ULL<<(2*(k-3)))-1)))continue;
                if(!(mix64(key)&(stride-1)))fn(key,p-k+1,x>y);
            }
        }
    }
    vector<LRSeed> local_seeds(const string&s,uint32_t id)const{
        vector<LRSeed>v;
        v.reserve(s.size()/stride+16);
        eachseed(s,[&](uint64_t key,int p,bool rev){
            v.push_back({
                key,id,uint32_t(p)|(uint32_t(rev)<<31)
            });
        });
        sort(v.begin(),v.end(),[](const LRSeed&a,const LRSeed&b){
            return a.key<b.key||(a.key==b.key&&a.pos<b.pos);
        });
        size_t n=0;
        int max_copies=3;
        if(getenv("RILL_UNIQUE_LOCAL")||(ont&&!getenv("RILL_NO_UNIQUE_LOCAL"))){
            size_t unique=0;
            for(size_t a=0;a<v.size();){
                size_t z=a+1;
                while(z<v.size()&&v[z].key==v[a].key)z++;
                unique+=z-a==1;
                a=z;
            }
            if(unique>=8)max_copies=1;
        }
        for(size_t a=0;a<v.size();){
            size_t z=a+1;
            while(z<v.size()&&v[z].key==v[a].key)z++;
            if(z-a<=size_t(max_copies))for(size_t j=a;j<z;j++)v[n++]=v[j];
            a=z;
        }
        v.resize(n);
        return v;
    }
    string sequence(uint32_t id)const{
        return unpack(data->p+meta[id].offset,meta[id].len);
    }
    int at(uint32_t id,int pos,bool rev)const{
        if(rev)pos=meta[id].len-1-pos;
        if(pos<0||pos>=(int)meta[id].len)return -1;
        auto*p=data->p+meta[id].offset;
        int x=(p[pos/4]>>(2*(pos%4)))&3;
        return rev?3-x:x;
    }
    bool end_support(const string&s,uint32_t target,bool rev,int d,int qlo,int qhi)const{
        int width=ont?9:13,required=1,trials=ont?(getenv("RILL_RAW_ENDCHECK")?10:6):4;
        int radius=ont?max(100,min(2000,(qhi-qlo)/100)):(cleanup?max(32,min(512,(qhi-qlo)/2000)):32);
        uint64_t mask=(1ULL<<(2*width))-1;
        for(int side=0;side<2;side++){
            int support=0;
            for(int probe=0;probe<trials;probe++){
                int qp=side?qhi-width-6-probe*24:qlo+6+probe*24;
                if(qp<qlo||qp+width>qhi)continue;
                uint64_t key=0;
                for(int j=0;j<width;j++)key=(key<<2)|base(s[qp+j]);
                int center=qp-d,a=max(0,center-radius),z=min<int>(meta[target].len,center+radius+width);
                uint64_t x=0;
                bool found=false;
                for(int j=a;j<z;j++){
                    x=((x<<2)|at(target,j,rev))&mask;
                    if(j-a+1>=width&&x==key){
                        found=true;
                        break;
                    }
                }
                support+=found;
                if(support>=required)break;
            }
            if(support<required)return false;
        }
        return true;
    }
    vector<LROverlap> overlaps(uint32_t id,const string&s,const vector<uint8_t>*exclude=nullptr,bool details=false)const{
        vector<LRAnchor> hits;
        auto query_seeds=local_seeds(s,id);
        for(auto&qs:query_seeds){
            uint64_t key=qs.key;
            int qp=qs.pos&0x7fffffff;
            bool qr=qs.pos>>31;
            uint32_t pre=key>>(2*k-16);
            auto lo=lower_bound(seeds.begin()+prefix[pre],seeds.begin()+prefix[pre+1],key,[](const LRSeed&a,uint64_t b){
                return a.key<b;
            });
            auto hi=upper_bound(lo,seeds.begin()+prefix[pre+1],key,[](uint64_t a,const LRSeed&b){
                return a<b.key;
            });
            if(hi-lo>600)continue;
            for(auto it=lo;it!=hi;it++){
                uint32_t j=it->read;
                if(j==id||(exclude&&(*exclude)[j]))continue;
                bool rev=qr^(it->pos>>31);
                int tp=it->pos&0x7fffffff;
                if(rev)tp=meta[j].len-k-tp;
                hits.push_back({
                    j*2+(uint32_t)rev,qp-tp,qp,tp
                });
            }
        }
        sort(hits.begin(),hits.end(),[](const LRAnchor&a,const LRAnchor&b){
            return a.target<b.target||(a.target==b.target&&a.diag<b.diag);
        });
        vector<LROverlap>out;
        for(size_t a=0;a<hits.size();){
            size_t z=a+1;
            while(z<hits.size()&&hits[z].target==hits[a].target)z++;
            if(z-a<3){
                a=z;
                continue;
            }
            uint32_t target=hits[a].target>>1;
            bool rev=hits[a].target&1;
            int shorter=min<size_t>(s.size(),meta[target].len);
            int tol=ont?max(80,shorter/50):max(30,shorter/150);
            size_t best=a,bend=a,lo=a;
            for(size_t j=a;j<z;j++){
                while(hits[j].diag-hits[lo].diag>tol)lo++;
                if(j-lo>bend-best){
                    best=lo;
                    bend=j;
                }
            }
            bend++;
            if(bend-best<3){
                a=z;
                continue;
            }
            int d=hits[(best+bend)/2].diag;
            int qlo=max(0,d),qhi=min<int>(s.size(),d+meta[target].len);
            int ov=qhi-qlo;
            int minov=min<double>(max<double>(600,double(stride)*3),min(s.size(),(size_t)meta[target].len)*.65);
            if(ov<minov){
                a=z;
                continue;
            }
            vector<pair<int,int>>anchors;
            anchors.reserve(bend-best);
            for(size_t j=best;j<bend;j++)if(hits[j].q>=qlo-30&&hits[j].q<qhi+30)anchors.push_back({
                hits[j].q,hits[j].t
            });
            sort(anchors.begin(),anchors.end());
            anchors.erase(unique(anchors.begin(),anchors.end()),anchors.end());
            if(anchors.size()<3||anchors.back().first-anchors.front().first<min(500,int(ov*.35))){
                a=z;
                continue;
            }
            if(anchors.front().first-qlo>max<double>(double(stride)*4,ov/3)||qhi-anchors.back().first-k>max<double>(double(stride)*4,ov/3)){
                a=z;
                continue;
            }
            int matches=0,compared=0;
            for(size_t n=0;n<min<size_t>(cleanup?32:8,anchors.size());n++){
                auto an=anchors[n*(anchors.size()-1)/max<size_t>(1,min<size_t>(cleanup?32:8,anchors.size())-1)];
                for(int shift=-24;shift<k+24;shift++){
                    if(shift>=0&&shift<k)continue;
                    int q=an.first+shift,t=an.second+shift;
                    if(q<0||q>=(int)s.size())continue;
                    int c=at(target,t,rev);
                    if(c<0)continue;
                    compared++;
                    matches+=c==base(s[q]);
                }
            }
            float identity=compared?float(matches)/compared:0;
            if(identity<(cleanup?(ont?.85f:.97f):(ont?.66f:.90f))){
                a=z;
                continue;
            }
            if(!getenv("RILL_NO_ENDCHECK")&&(!ont||cleanup||getenv("RILL_RAW_ENDCHECK"))&&!end_support(s,target,rev,d,qlo,qhi)){
                a=z;
                continue;
            }
            auto cut=anchors[anchors.size()/2];
            LROverlap o;
            o.target=target;
            o.rev=rev;
            o.diag=d;
            o.overlap=ov;
            o.cutq=cut.first+k/2;
            o.cutt=rev?meta[target].len-(cut.second+k/2):cut.second+k/2;
            o.identity=identity;
            if(details)o.anchors=move(anchors);
            out.push_back(move(o));
            a=z;
        }
        return out;
    }
};
struct LRPile {
    uint16_t v[5]={
    };
};
static void lr_vote(vector<LRPile>&pile,int start,int end,int p,int b){
    if(p>=start&&p<end&&b>=0&&b<5){
        auto&x=pile[p-start].v[b];
        if(x<65535)x++;
    }
}
static void lr_align_vote(const string&q,const string&t,int qa,int qb,int ta,int tb,int start,int end,vector<LRPile>&pile,map<pair<int,string>,int>&insertions,bool ont){
    if(qb<=start||qa>=end||qa<0||ta<0||qb>(int)q.size()||tb>(int)t.size()||qb<qa||tb<ta)return;
    int n=qb-qa,m=tb-ta;
    if(!n&&!m)return;
    if(n>5000||m>5000)return;
    int mism=0,run=0,longest=0;
    if(n==m){
        for(int i=0;i<n;i++){
            if(q[qa+i]!=t[ta+i]){
                mism++;
                run++;
                longest=max(longest,run);
            }else run=0;
        }
        if(!mism||(!ont&&longest<=2&&mism<max(3,n/25))){
            for(int i=0;i<n;i++)lr_vote(pile,start,end,qa+i,base(t[ta+i]));
            return;
        }
    }
    // Exact flanks are cheap and reduce the local dynamic-programming rectangle.
    while(n&&m&&q[qa]==t[ta]){
        lr_vote(pile,start,end,qa,base(t[ta]));
        qa++;
        ta++;
        n--;
        m--;
    } while(n&&m&&q[qa+n-1]==t[ta+m-1]){
        lr_vote(pile,start,end,qa+n-1,base(t[ta+m-1]));
        n--;
        m--;
    }
    if(!n){
        if(m&&qa>=start&&qa<end&&m<=30)insertions[{
            qa,t.substr(ta,m)
        }]++;
        return;
    }
    if(!m){
        for(int i=0;i<n;i++)lr_vote(pile,start,end,qa+i,4);
        return;
    }
    int band=max(ont?24:8,abs(n-m)+8);
    if(band>160)return;
    int width=2*band+1,inf=30000;
    vector<int>prev(width,inf),cur(width,inf);
    vector<uint8_t>trace((size_t)(n+1)*width,3);
    for(int j=0;j<=min(m,band);j++){
        prev[j+band]=j;
        trace[j+band]=2;
    }
    for(int i=1;i<=n;i++){
        fill(cur.begin(),cur.end(),inf);
        int lo=max(0,i-band),hi=min(m,i+band);
        for(int j=lo;j<=hi;j++){
            int slot=j-i+band;
            int best=inf;
            uint8_t dir=3;
            if(j>0&&slot>=0&&slot<width){
                best=prev[slot]+(q[qa+i-1]!=t[ta+j-1]);
                dir=0;
            }
            if(slot+1<width&&prev[slot+1]+1<best){
                best=prev[slot+1]+1;
                dir=1;
            }
            if(j>0&&slot>0&&cur[slot-1]+1<best){
                best=cur[slot-1]+1;
                dir=2;
            }
            cur[slot]=best;
            trace[(size_t)i*width+slot]=dir;
        }
        prev.swap(cur);
    }
    int i=n,j=m;
    if(m-n+band<0||m-n+band>=width||prev[m-n+band]>max(n,m)*(ont?.30:.15)+5)return;
    vector<pair<int,string>>ins;
    while(i>0||j>0){
        int slot=j-i+band;
        if(slot<0||slot>=width)return;
        int dir=trace[(size_t)i*width+slot];
        if(dir==0&&i&&j){
            lr_vote(pile,start,end,qa+i-1,base(t[ta+j-1]));
            i--;
            j--;
        }else if(dir==1&&i){
            lr_vote(pile,start,end,qa+i-1,4);
            i--;
        }else if(dir==2&&j){
            string x;
            int loc=qa+i;
            while(j>0){
                slot=j-i+band;
                if(slot<0||slot>=width||trace[(size_t)i*width+slot]!=2)break;
                x+=t[ta+j-1];
                j--;
            }
            reverse(x.begin(),x.end());
            if(loc>=start&&loc<end&&!x.empty()&&x.size()<=30)ins.push_back({
                loc,move(x)
            });
        }else return;
    }
    for(auto&x:ins)insertions[x]++;
}
static string lr_consensus(const LRStore&store,const string&q,uint32_t id,int start,int end,bool whole=false){
    if(end<=start)return "";
    if(getenv("RILL_NO_POLISH"))return q.substr(start,end-start);
    auto ovs=store.overlaps(id,q,nullptr,true);
    vector<LRPile>pile(end-start);
    for(int p=start;p<end;p++)lr_vote(pile,start,end,p,base(q[p]));
    map<pair<int,string>,int>insertions;
    sort(ovs.begin(),ovs.end(),[](const LROverlap&a,const LROverlap&b){
        return a.identity>b.identity;
    });
    if(!whole&&ovs.size()>60)ovs.resize(60);
    for(auto&o:ovs){
        if(o.anchors.empty())continue;
        if(whole&&(o.identity<.70||!store.end_support(q,o.target,o.rev,o.diag,max(0,o.diag),min<int>(q.size(),o.diag+store.meta[o.target].len))))continue;
        string t=store.sequence(o.target);
        if(o.rev)t=rc(move(t));
        vector<pair<int,int>>chain;
        for(auto&a:o.anchors){
            if(chain.empty()||(a.first>=chain.back().first+store.k&&a.second>=chain.back().second+store.k))chain.push_back(a);
        }
        if(chain.empty())continue;
        int q0=max(0,chain.front().first-chain.front().second),t0=max(0,chain.front().second-chain.front().first);
        for(auto&a:chain){
            lr_align_vote(q,t,q0,a.first,t0,a.second,start,end,pile,insertions,store.ont);
            for(int b=0;b<store.k;b++)lr_vote(pile,start,end,a.first+b,base(t[a.second+b]));
            q0=a.first+store.k;
            t0=a.second+store.k;
        }
        int tail=min((int)q.size()-q0,(int)t.size()-t0);
        lr_align_vote(q,t,q0,q0+tail,t0,t0+tail,start,end,pile,insertions,store.ont);
    }
    string out;
    out.reserve(end-start);
    auto it=insertions.begin();
    for(int p=start;p<end;p++){
        auto&v=pile[p-start];
        int depth=0,winner=base(q[p]);
        for(int b=0;b<5;b++){
            depth+=v.v[b];
            if(v.v[b]>v.v[winner])winner=b;
        }
        string ins;
        int votes=0;
        while(it!=insertions.end()&&it->first.first<p)it++;
        auto jt=it;
        while(jt!=insertions.end()&&jt->first.first==p){
            if(jt->second>votes){
                votes=jt->second;
                ins=jt->first.second;
            }
            jt++;
        }
        if(votes>=2&&votes*2>depth)out+=ins;
        if(winner==4){
            if(v.v[4]*2<=depth)out+=q[p];
        }else out+=dna(winner);
    }
    return out;
}
static string lr_polish(const LRStore&store,uint32_t id,int start,int end){
    string q=store.sequence(id);
    return lr_consensus(store,q,id,start,end);
}
static uint64_t lr_layout(LRStore&store,bool polishing,const string&outpath){
    size_t n=store.meta.size();
    if(!n){
        FILE*f=fopen(outpath.c_str(),"wb");
        if(f)fclose(f);
        return 0;
    }
    vector<uint8_t>contained(n,0);
    vector<uint32_t>parent(n,UINT32_MAX);
    logmsg("finding long-read containment");
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,16)
    for(size_t i=0;i<n;i++){
        string s=store.sequence(i);
        auto os=store.overlaps(i,s);
        float best=0;
        for(auto&o:os){
            int slack=store.ont?200:100;
            int tl=store.meta[o.target].len,ql=s.size();
            bool larger=tl>ql||(tl==ql&&o.target<i);
            if(larger&&o.diag<=slack&&o.diag+tl>=ql-slack&&o.overlap>ql*.92&&o.identity>(store.ont?.76:.95)){
                float score=o.identity*o.overlap;
                if(score>best){
                    best=score;
                    contained[i]=1;
                    parent[i]=o.target;
                }
            }
        }
    }
    uint64_t nc=accumulate(contained.begin(),contained.end(),uint64_t(0));
    logmsg("contained reads "+to_string(nc)+"; building dovetail graph");
    vector<vector<LRLink>> candidates(n*2);
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,16)
    for(size_t i=0;i<n;i++)if(!contained[i]){
        string s=store.sequence(i);
        auto os=store.overlaps(i,s,&contained);
        for(auto&o:os){
            int ql=s.size(),tl=store.meta[o.target].len,d=o.diag;
            int side=-1;
            if(d>30&&d+tl>ql+30)side=1;
            else if(d< -30&&d+tl<ql-30)side=0;
            else continue;
            uint32_t other=o.target*2+(side?(uint32_t)o.rev:(uint32_t)!o.rev);
            float score=o.overlap*pow(o.identity,store.ont?1.5:8);
            candidates[2*i+side].push_back({
                other,o.cutq,o.cutt,score
            });
        }
        for(int side=0;side<2;side++){
            auto&v=candidates[2*i+side];
            sort(v.begin(),v.end(),[](const LRLink&a,const LRLink&b){
                return a.score>b.score||(a.score==b.score&&a.other<b.other);
            });
            size_t cap=store.ont?32:12;
            if(v.size()>cap)v.resize(cap);
        }
    }
    vector<uint8_t>preferred(candidates.size(),255);
    uint64_t ambiguous=0;
    auto displacement=[&](uint32_t end,const LRLink&e){
        int a=(end&1)?e.herecut:store.meta[end>>1].len-e.herecut;
        int b=(e.other&1)?store.meta[e.other>>1].len-e.therecut:e.therecut;
        return a-b;
    };
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,128) reduction(+:ambiguous)
    for(size_t end=0;end<candidates.size();end++){
        auto&v=candidates[end];
        if(v.empty())continue;
        vector<int>remain;
        for(int i=0;i<(int)v.size();i++){
            bool transitive=false;
            int di=displacement(end,v[i]);
            for(int j=0;j<(int)v.size()&&!transitive;j++)if(i!=j){
                int dj=displacement(end,v[j]);
                if(dj>=di-20)continue;
                uint32_t middle=v[j].other^1;
                for(auto&w:candidates[middle])if(w.other==v[i].other){
                    int expect=dj+displacement(middle,w);
                    int tolerance=store.ont?max<int>(150,store.meta[end>>1].len/200):max<int>(40,store.meta[end>>1].len/1000);
                    if(abs(expect-di)<=tolerance){
                        transitive=true;
                        break;
                    }
                }
            }
            if(!transitive)remain.push_back(i);
        }
        if(remain.empty())continue;
        int best=remain[0];
        bool fork=false;
        for(size_t j=1;j<remain.size();j++)if(v[remain[j]].score>=v[best].score*.6){
            fork=true;
            break;
        }
        if(fork)ambiguous++;
        else preferred[end]=best;
    }
    logmsg("overlap branches left unresolved: "+to_string(ambiguous));
    struct Choice{
        uint32_t a,b,ca,cb;
        float score;
    };
    vector<Choice>choices;
    for(uint32_t e=0;e<candidates.size();e++)for(size_t ci=0;ci<candidates[e].size();ci++){
        auto&v=candidates[e][ci];
        if(!getenv("RILL_GREEDY")&&(preferred[e]!=ci||preferred[v.other]==255||candidates[v.other][preferred[v.other]].other!=e))continue;
        if(e<v.other){
            auto&w=candidates[v.other];
            auto it=find_if(w.begin(),w.end(),[&](const LRLink&x){
                return x.other==e;
            });
            if(it!=w.end())choices.push_back({
                e,v.other,v.herecut,v.therecut,min(v.score,it->score)
            });
        }
    }
    vector<vector<LRLink>>().swap(candidates);
    sort(choices.begin(),choices.end(),[](const Choice&a,const Choice&b){
        return a.score>b.score||(a.score==b.score&&a.a<b.a);
    });
    vector<LRLink>links(n*2);
    size_t joined=0;
    for(auto&c:choices)if(links[c.a].other==UINT32_MAX&&links[c.b].other==UINT32_MAX){
        links[c.a]={
            c.b,c.ca,c.cb,c.score
        };
        links[c.b]={
            c.a,c.cb,c.ca,c.score
        };
        joined++;
    }
    vector<Choice>().swap(choices);
    struct Piece{
        uint32_t id;
        int start,end;
        bool rev;
    };
    vector<vector<Piece>>paths;
    vector<uint8_t>seen(n,0);
    auto trace=[&](uint32_t entry){
        vector<Piece>path;
        int start=0;
        while(true){
            uint32_t id=entry>>1;
            bool rev=entry&1;
            if(seen[id]||contained[id])break;
            seen[id]=1;
            auto&edge=links[entry^1];
            int stop=store.meta[id].len;
            if(edge.other!=UINT32_MAX&&!seen[edge.other>>1])stop=rev?store.meta[id].len-edge.herecut:edge.herecut;
            if(stop<start){
                stop=store.meta[id].len;
                edge.other=UINT32_MAX;
            }
            int a=rev?store.meta[id].len-stop:start,b=rev?store.meta[id].len-start:stop;
            path.push_back({
                id,a,b,rev
            });
            if(edge.other==UINT32_MAX||seen[edge.other>>1])break;
            uint32_t next=edge.other;
            start=(next&1)?store.meta[next>>1].len-edge.therecut:edge.therecut;
            entry=next;
        }
        if(!path.empty())paths.push_back(move(path));
    };
    for(uint32_t i=0;i<n;i++)if(!seen[i]&&!contained[i]){
        if(links[2*i].other==UINT32_MAX)trace(2*i);
        else if(links[2*i+1].other==UINT32_MAX)trace(2*i+1);
    }
    for(uint32_t i=0;i<n;i++)if(!seen[i]&&!contained[i])trace(2*i);
    logmsg("selected "+to_string(joined)+" overlaps; polishing "+to_string(paths.size())+" paths");
    FILE*out=fopen(outpath.c_str(),"wb");
    if(!out)throw runtime_error("cannot create consensus archive");
    vector<char>output_buffer(1<<20);
    setvbuf(out,output_buffer.data(),_IOFBF,output_buffer.size());
    atomic<size_t>done{
        0
    };
    // Bounded batches preserve path order independently of worker completion.
    for(size_t first=0;first<paths.size();){
        size_t last=first,expected=0;
        while(last<paths.size()&&last-first<size_t(THREADS)*32){
            for(auto&p:paths[last])expected+=max(0,p.end-p.start);
            last++;
            if(expected>=(128ULL<<20))break;
        }
        vector<string>consensus(last-first);
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,1)
        for(size_t i=first;i<last;i++){
            auto&s=consensus[i-first];
            for(auto&p:paths[i]){
                string piece=polishing?lr_polish(store,p.id,p.start,p.end):store.sequence(p.id).substr(p.start,p.end-p.start);
                if(p.rev)piece=rc(move(piece));
                s+=piece;
            }
        }
        for(auto&s:consensus)if(s.size()>=500){
            write_packed(out,s);
            done++;
        }
        first=last;
    }
    fclose(out);
    logmsg("long-read consensus complete");
    return done;
}
static string longassemble(const vector<Input>&inputs,const string&dir){
    bool ont=false;
    for(auto&i:inputs)ont|=i.tech=="ont";
    string path=dir+"/long-consensus-0.bin";
    uint64_t n=0;
    unique_ptr<LRStore>raw;
    {
        auto store=make_unique<LRStore>();
        store->load(inputs,dir);
        n=lr_layout(*store,true,path);
        if(ont&&!getenv("RILL_NO_WHOLE_POLISH"))raw=move(store);
    }
    if(!raw)fs::remove(dir+"/long-reads.bin");
    for(int round=0;round<4&&n>1;round++){
        logmsg("reconciling consensus paths, round "+to_string(round+1));
        string next=dir+"/long-consensus-"+to_string(round+1)+".bin";
        uint64_t count;
        {
            LRStore store;
            store.ont=ont;
            store.cleanup=true;
            store.load_contig_file(path);
            count=lr_layout(store,false,next);
        }
        fs::remove(path);
        path=next;
        if(count==n)break;
        n=count;
    }
    if(raw){
        int rounds=getenv("RILL_WHOLE_ROUNDS")?max(1,min(3,atoi(getenv("RILL_WHOLE_ROUNDS")))):1;
        for(int round=0;round<rounds;round++){
            logmsg("polishing final ONT paths against original reads, round "+to_string(round+1));
            string next=dir+"/long-polished-"+to_string(round)+".bin";
            FILE*f=fopen(next.c_str(),"wb");
            if(!f)throw runtime_error("cannot create polished archive");
            {
                Mapped m(path);
                auto records=scan_packed(m);
                for(size_t a=0;a<records.size();){
                    size_t z=a,expected=0;
                    while(z<records.size()&&z-a<size_t(THREADS)*16){
                        expected+=records[z++].len;
                        if(expected>=(64ULL<<20))break;
                    }
                    vector<string>polished(z-a);
#pragma omp parallel for num_threads(THREADS) schedule(dynamic,1)
                    for(size_t j=a;j<z;j++){
                        string s=unpack(m.p+records[j].offset,records[j].len);
                        polished[j-a]=lr_consensus(*raw,s,UINT32_MAX,0,s.size(),true);
                    }
                    for(auto&s:polished)if(s.size()>=500)write_packed(f,s);
                    a=z;
                }
            }
            fclose(f);
            fs::remove(path);
            path=next;
            logmsg("final ONT consensus complete");
        }
        raw.reset();
        fs::remove(dir+"/long-reads.bin");
    }
    return path;
}

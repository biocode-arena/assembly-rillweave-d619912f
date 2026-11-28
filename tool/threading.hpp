// Resolve a short repeated path only when fragments support a complete pairing
// of its distinct flanks. The sequence graph itself supplies all anchors.
static void thread_repeats(vector<Unit>&u,const string&cache,const string&paircache){
    struct Repeat {
        uint32_t id;
        array<vector<uint32_t>,2>flanks;
        array<uint32_t,16>votes{
        };
    };
    struct Anchor {
        uint64_t key;
        uint32_t repeat;
        int32_t pos;
        uint8_t branch,strand;
    };
    vector<Repeat>repeats;
    vector<Anchor>anchors;
    const int seed=21;
    const size_t repeat_limit=fs::exists(paircache)?1000:350;
    for(uint32_t id=0;id<u.size();id++)if(!u[id].dead&&u[id].seq.size()<=repeat_limit){
        int left=deg(u,id*2),right=deg(u,id*2+1);
        if(left<2||left>4||left!=right)continue;
        Repeat r;
        r.id=id;
        bool eligible=true;
        for(int side=0;side<2;side++)for(uint32_t e:u[id].adj[side])if(!u[e>>1].dead){
            if((e>>1)==id||deg(u,e)!=1||u[e>>1].seq.size()<size_t(K+21)){
                eligible=false;
                break;
            }
            r.flanks[side].push_back(e);
        }
        if(!eligible)continue;
        uint32_t rid=repeats.size();
        for(int side=0;side<2;side++)for(int branch=0;branch<(int)r.flanks[side].size();branch++){
            uint32_t e=r.flanks[side][branch];
            bool reverse=side?(e&1):!(e&1);
            string flank=reverse?rc(u[e>>1].seq):u[e>>1].seq;
            int junction=side?K-1:flank.size()-(K-1);
            for(int shift=0;shift<3;shift++){
                int p=side?junction-14+7*shift:junction-21+7*shift;
                if(p<0||p+seed>(int)flank.size())continue;
                uint64_t x=code(flank,p,seed),y=revcode(x,seed);
                int rel=side?int(u[id].seq.size())-(K-1)+p:p-junction;
                anchors.push_back({
                    min(x,y),rid,rel,uint8_t(side*4+branch),uint8_t(x>y)
                });
            }
        }
        repeats.push_back(move(r));
    }
    if(repeats.empty())return;
    sort(anchors.begin(),anchors.end(),[](const Anchor&a,const Anchor&b){
        return a.key<b.key;
    });
    vector<size_t>prefix(4097);
    size_t at=0;
    for(int p=0;p<=4096;p++){
        while(at<anchors.size()&&(anchors[at].key>>30)<(uint64_t)p)at++;
        prefix[p]=at;
    }
    size_t bloom_bits=1024;
    while(bloom_bits<anchors.size()*16)bloom_bits*=2;
    vector<uint64_t>bloom((bloom_bits+63)/64,0);
    auto setbit=[&](uint64_t p){
        p&=bloom_bits-1;
        bloom[p/64]|=1ULL<<(p%64);
    };
    auto bit=[&](uint64_t p){
        p&=bloom_bits-1;
        return (bloom[p/64]>>(p%64))&1;
    };
    for(auto&a:anchors){
        uint64_t h=mix64(a.key);
        setbit(h);
        setbit(h>>32);
    }
    struct Hit {
        uint32_t repeat;
        int32_t offset;
        uint8_t branch,reverse;
    };
    vector<pair<string,string>>batch;
    batch.reserve(8192);
    uint64_t support=0;
    auto process=[&](){
        uint64_t local_support=0;
#pragma omp parallel for num_threads(THREADS) schedule(static) reduction(+:local_support)
        for(size_t n=0;n<batch.size();n++){
            auto&s=batch[n].first;
            auto&q=batch[n].second;
            vector<Hit>hits;
            uint64_t x=0,y=0,mask=(1ULL<<42)-1;
            int valid=0;
            for(int p=0;p<(int)s.size();p++){
                int b=base(s[p]);
                if(b<0||q[p]<38){
                    valid=0;
                    x=y=0;
                    continue;
                }
                x=((x<<2)|b)&mask;
                y=(y>>2)|(uint64_t(3-b)<<40);
                if(++valid<seed)continue;
                uint64_t key=min(x,y),h=mix64(key);
                if(!bit(h)||!bit(h>>32))continue;
                int pre=key>>30;
                auto lo=lower_bound(anchors.begin()+prefix[pre],anchors.begin()+prefix[pre+1],key,[](const Anchor&a,uint64_t b){
                    return a.key<b;
                });
                auto hi=upper_bound(lo,anchors.begin()+prefix[pre+1],key,[](uint64_t a,const Anchor&b){
                    return a<b.key;
                });
                if(hi-lo>16)continue;
                for(auto it=lo;it!=hi;it++){
                    bool rev=(x>y)^it->strand;
                    int pos=rev?int(s.size())-1-p:p-seed+1;
                    hits.push_back({
                        it->repeat,pos-it->pos,it->branch,uint8_t(rev)
                    });
                }
            }
            sort(hits.begin(),hits.end(),[](const Hit&a,const Hit&b){
                if(a.repeat!=b.repeat)return a.repeat<b.repeat;
                if(a.reverse!=b.reverse)return a.reverse<b.reverse;
                return a.offset<b.offset;
            });
            vector<pair<uint32_t,uint8_t>>votes;
            for(size_t p=0;p<hits.size();){
                size_t z=p+1;
                while(z<hits.size()&&hits[z].repeat==hits[p].repeat&&hits[z].reverse==hits[p].reverse&&hits[z].offset-hits[p].offset<=3)z++;
                int l=0,r=0;
                for(size_t j=p;j<z;j++){
                    if(hits[j].branch<4)l|=1<<hits[j].branch;
                    else r|=1<<(hits[j].branch-4);
                }
                if(bits(l)==1&&bits(r)==1)votes.push_back({
                    hits[p].repeat,uint8_t(4*__builtin_ctz(l)+__builtin_ctz(r))
                });
                p=z;
            }
            sort(votes.begin(),votes.end());
            votes.erase(unique(votes.begin(),votes.end()),votes.end());
            for(auto&v:votes){
                __atomic_fetch_add(&repeats[v.first].votes[v.second],uint32_t(1),__ATOMIC_RELAXED);
                local_support++;
            }
        }
        support+=local_support;
        batch.clear();
    };
    cached_short(cache,[&](const string&s,const string&q){
        batch.push_back({
            s,q
        });
        if(batch.size()==8192)process();
    });
    if(!batch.empty())process();
    uint64_t pair_support=0;
    if(!getenv("RILL_NO_PAIR_THREADING")&&fs::exists(paircache)){
        // Mate two was reverse-complemented while caching, so both observations
        // have the same expected orientation along a fragment.
        auto locate=[&](const string&s,const string&q){
            vector<Hit>hits;
            uint64_t x=0,y=0,mask=(1ULL<<42)-1;
            int valid=0;
            for(int p=0;p<(int)s.size();p++){
                int b=base(s[p]);
                if(b<0||q[p]<38){
                    x=y=0;
                    valid=0;
                    continue;
                }
                x=((x<<2)|b)&mask;
                y=(y>>2)|(uint64_t(3-b)<<40);
                if(++valid<seed)continue;
                uint64_t key=min(x,y),h=mix64(key);
                if(!bit(h)||!bit(h>>32))continue;
                int pre=key>>30;
                auto lo=lower_bound(anchors.begin()+prefix[pre],anchors.begin()+prefix[pre+1],key,[](const Anchor&a,uint64_t b){
                    return a.key<b;
                });
                auto hi=upper_bound(lo,anchors.begin()+prefix[pre+1],key,[](uint64_t a,const Anchor&b){
                    return a<b.key;
                });
                if(hi-lo>16)continue;
                for(auto it=lo;it!=hi;it++){
                    bool rev=(x>y)^it->strand;
                    int pos=rev?int(s.size())-1-p:p-seed+1;
                    hits.push_back({
                        it->repeat,pos-it->pos,it->branch,uint8_t(rev)
                    });
                }
            }
            sort(hits.begin(),hits.end(),[](const Hit&a,const Hit&b){
                return a.repeat<b.repeat;
            });
            return hits;
        };
        auto pair_process=[&](){
            uint64_t linked=0;
#pragma omp parallel for num_threads(THREADS) schedule(static) reduction(+:linked)
            for(size_t i=0;i<batch.size()/2;i++){
                auto&a=batch[2*i];
                auto&b=batch[2*i+1];
                auto left=locate(a.first,a.second),right=locate(b.first,b.second);
                vector<pair<uint32_t,uint8_t>>votes;
                size_t j=0;
                for(auto&x:left){
                    while(j<right.size()&&right[j].repeat<x.repeat)j++;
                    for(size_t z=j;z<right.size()&&right[z].repeat==x.repeat;z++){
                        auto&y=right[z];
                        if(x.reverse!=y.reverse)continue;
                        int span=0,assignment=-1;
                        if(!x.reverse&&x.branch<4&&y.branch>=4){
                            span=x.offset-y.offset+b.first.size();
                            assignment=x.branch*4+y.branch-4;
                        }
                        if(x.reverse&&x.branch>=4&&y.branch<4){
                            span=y.offset-x.offset+a.first.size();
                            assignment=y.branch*4+x.branch-4;
                        }
                        if(assignment>=0&&span>=int(max(a.first.size(),b.first.size()))-20&&span<=1000)votes.push_back({
                            x.repeat,uint8_t(assignment)
                        });
                    }
                }
                sort(votes.begin(),votes.end());
                votes.erase(unique(votes.begin(),votes.end()),votes.end());
                for(size_t p=0;p<votes.size();){
                    size_t z=p+1;
                    while(z<votes.size()&&votes[z].first==votes[p].first)z++;
                    if(z==p+1){
                        __atomic_fetch_add(&repeats[votes[p].first].votes[votes[p].second],uint32_t(1),__ATOMIC_RELAXED);
                        linked++;
                    }
                    p=z;
                }
            }
            pair_support+=linked;
            batch.clear();
        };
        cached_short(paircache,[&](const string&s,const string&q){
            batch.push_back({
                s,q
            });
            if(batch.size()==8192)pair_process();
        });
        if(!batch.empty())pair_process();
    }
    uint64_t solved=0;
    for(auto&r:repeats){
        if(u[r.id].dead)continue;
        int n=r.flanks[0].size();
        vector<int>pairing(n,-1);
        int used=0;
        bool good=true;
        for(int a=0;a<n;a++){
            int best=0;
            for(int b=1;b<n;b++)if(r.votes[4*a+b]>r.votes[4*a+best])best=b;
            uint32_t count=r.votes[4*a+best],other=0;
            for(int b=0;b<n;b++)if(b!=best)other=max(other,r.votes[4*a+b]);
            if(count<2||other*3>=count||(used&(1<<best))){
                good=false;
                break;
            }
            for(int c=0;c<n;c++)if(c!=a&&r.votes[4*c+best]*3>=count){
                good=false;
                break;
            }
            if(!good)break;
            pairing[a]=best;
            used|=1<<best;
        }
        if(!good)continue;
        string sequence=u[r.id].seq;
        float coverage=u[r.id].cov;
        u[r.id].dead=true;
        for(int a=0;a<n;a++){
            uint32_t left=r.flanks[0][a],right=r.flanks[1][pairing[a]],id=u.size();
            Unit copy;
            copy.seq=sequence;
            copy.cov=coverage/n;
            copy.adj[0]={
                left
            };
            copy.adj[1]={
                right
            };
            u.push_back(move(copy));
            for(auto&e:u[left>>1].adj[left&1])if(e==r.id*2)e=id*2;
            for(auto&e:u[right>>1].adj[right&1])if(e==r.id*2+1)e=id*2+1;
        }
        solved++;
    }
    logmsg("read threading: "+to_string(solved)+" of "+to_string(repeats.size())+" short repeats resolved using "+to_string(support)+" fragment links and "+to_string(pair_support)+" paired links");
}

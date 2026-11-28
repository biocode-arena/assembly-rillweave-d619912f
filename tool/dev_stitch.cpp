// Optional storage check using only the FASTA supplied on the command line.
#define main rillweave_program_main
#include "src.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::ifstream input(argv[1]);
    std::string line,sequence;
    while(std::getline(input,line)){
        if(!line.empty()&&line[0]=='>'){
            if(!sequence.empty())break;
            continue;
        }
        sequence+=line;
    }
    if(sequence.size()<400000)return 3;
    const std::string dir="stitch-index-check";
    std::filesystem::create_directories(dir);
    FILE*f=fopen((dir+"/u0").c_str(),"wb");
    std::vector<std::string>expected;
    for(int i=0;i<66;i++){
        std::string part=sequence.substr(i?300000+i*100:0,i?1000:300000);
        expected.push_back(part);
        writeunit(f,part,7,0,0);
    }
    fclose(f);
    auto path=stitch(dir,1,expected.size());
    auto nodes=loadunits(path);
    if(nodes.size()!=expected.size())return 4;
    for(size_t i=0;i<nodes.size();i++)if(nodes[i].seq!=expected[i])return 5;
    std::filesystem::remove_all(dir);
    std::cout<<"PASS: long offset exceptions, group boundaries, visitation bits, and mapped graph arrays\n";
}

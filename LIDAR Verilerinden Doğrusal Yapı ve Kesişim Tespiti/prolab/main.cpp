#include <bits/stdc++.h>
using namespace std;

constexpr double PI = 3.14159265358979323846;

static double FOV_DEG   = 60.0;
static double FOV_RANGE = 3.0;
static double YAW_DEG   = 0.0;

struct LidarData { double angle_min=0, angle_max=0, angle_increment=0, range_min=0, range_max=1e9; vector<double> ranges; };
struct Point { double x=0, y=0; };
struct Line  { double a=0,b=0,c=0; vector<Point> inlier_points; };
struct Intersection { Point point; double angle_degrees=0; int line1_index=-1, line2_index=-1; };

static inline double clamp01(double v){ return max(0.0, min(1.0, v)); }
static inline double distPointLine(const Point& p, const Line& L){ return fabs(L.a*p.x + L.b*p.y + L.c)/hypot(L.a,L.b); }

static Point centroid(const vector<Point>& S){
    double sx=0, sy=0; for(const auto& p:S){ sx+=p.x; sy+=p.y; }
    int n=max(1,(int)S.size()); return {sx/n, sy/n};
}

static Line makeLineTwoPts(const Point& p1, const Point& p2){
    double a = p2.y - p1.y, b = p1.x - p2.x, n=hypot(a,b); if(n<1e-12) n=1;
    a/=n; b/=n; double c=-(a*p1.x + b*p1.y); return {a,b,c,{}};
}

static void segmentParams(const Line& L, const vector<Point>& S, double& tmin, double& tmax, Point& O, Point& dir){
    O = centroid(S); dir = {-L.b, L.a}; double dn=hypot(dir.x,dir.y); if(dn<1e-12) dn=1; dir.x/=dn; dir.y/=dn;
    tmin=1e18; tmax=-1e18;
    for(const auto& p:S){ double t=( (p.x-O.x)*dir.x + (p.y-O.y)*dir.y ); tmin=min(tmin,t); tmax=max(tmax,t); }
}

static bool lineIntersect(const Line& L1, const Line& L2, Point& P){
    double det = L1.a*L2.b - L2.a*L1.b; if(fabs(det)<1e-12) return false;
    P.x = (L1.b*L2.c - L2.b*L1.c)/det; P.y = (L2.a*L1.c - L1.a*L2.c)/det; return true;
}

static double angleBetween(const Line& L1, const Line& L2){
    double dot = fabs(L1.a*L2.a + L1.b*L2.b), m1=hypot(L1.a,L1.b), m2=hypot(L2.a,L2.b);
    if(m1<1e-12||m2<1e-12) return 0; double th=acos(clamp01(dot/(m1*m2)))*180.0/PI; return th;
}

static bool insideSegmentTube(const Point& p, const Line& L, const vector<Point>& inliers, double inner_offset, double tube_halfwidth){
    if(inliers.empty()) return false;
    Point O,dir; double tmin,tmax; segmentParams(L,inliers,tmin,tmax,O,dir);
    tmin+=inner_offset; tmax-=inner_offset; if(tmin>tmax) swap(tmin,tmax);
    double t=( (p.x-O.x)*dir.x + (p.y-O.y)*dir.y ); double perp=distPointLine(p,L);
    return (t>=tmin && t<=tmax && perp<=tube_halfwidth);
}

static void readToml(const string& file, LidarData& d){
    ifstream f(file); if(!f){ cerr<<"Hata: dosya acilamadi: "<<file<<"\n"; return; }
    string s((istreambuf_iterator<char>(f)), {});
    auto grab=[&](const string& key)->optional<double>{
        auto p=s.find(key); if(p==string::npos) return nullopt; p=s.find('=',p); if(p==string::npos) return nullopt;
        while(p<s.size() && (s[p]=='='||isspace((unsigned char)s[p]))) ++p;
        char* e=nullptr; double v=strtod(s.c_str()+p,&e); if(e==s.c_str()+p) return nullopt; return v;
    };
    if(auto v=grab("angle_min")) d.angle_min=*v;
    if(auto v=grab("angle_max")) d.angle_max=*v;
    if(auto v=grab("angle_increment")) d.angle_increment=*v;
    if(auto v=grab("range_min")) d.range_min=*v;
    if(auto v=grab("range_max")) d.range_max=*v;

    auto lb=s.find('['), rb=s.find(']', lb==string::npos?0:lb+1);
    if(lb!=string::npos && rb!=string::npos && rb>lb){
        string arr=s.substr(lb+1,rb-lb-1); for(char& c:arr) if(c==',') c=' ';
        stringstream ss(arr); double r; d.ranges.clear(); while(ss>>r) d.ranges.push_back(r);
    }
}

static vector<Point> lidarToPts(const LidarData& d){
    vector<Point> pts; pts.reserve(d.ranges.size());
    for(size_t i=0;i<d.ranges.size();++i){
        double r=d.ranges[i]; if(r<d.range_min || r>d.range_max) continue;
        double th=d.angle_min + i*d.angle_increment; pts.push_back({r*cos(th), r*sin(th)});
    }
    return pts;
}

static Line fitLineLeastSquares(const vector<Point>& inl){
    if(inl.size()<2) return {}; Point C=centroid(inl);
    double Sxx=0,Sxy=0,Syy=0; for(const auto& p:inl){ double x=p.x-C.x, y=p.y-C.y; Sxx+=x*x; Sxy+=x*y; Syy+=y*y; }
    double T=Sxx+Syy, D=Sxx*Syy - Sxy*Sxy, lam1=(T + sqrt(max(0.0,T*T-4*D)))/2.0;
    double vx=Sxy, vy=lam1-Sxx; if(fabs(vx)+fabs(vy)<1e-12){ vx=1; vy=0; }
    double dn=hypot(vx,vy); vx/=dn; vy/=dn; double a=vy, b=-vx; double n=hypot(a,b); a/=n; b/=n;
    double c=-(a*C.x + b*C.y); return {a,b,c,inl};
}

static vector<Line> findLinesRANSAC(vector<Point> pts){
    vector<Line> lines; const int MIN_INL=8, ITER=800; const double TH=0.10; mt19937 rng(42);
    while((int)pts.size()>=MIN_INL){
        int bestCnt=0; Line best{}; uniform_int_distribution<int> pick(0,(int)pts.size()-1);
        for(int it=0; it<ITER; ++it){
            int i=pick(rng), j=pick(rng); if(i==j) continue; Line L=makeLineTwoPts(pts[i],pts[j]);
            vector<Point> inl; for(auto& p:pts) if(distPointLine(p,L)<TH) inl.push_back(p);
            if((int)inl.size()>bestCnt){ bestCnt=inl.size(); best=fitLineLeastSquares(inl); }
        }
        if(bestCnt<MIN_INL) break;
        vector<Point> rem; for(auto& p:pts) if(distPointLine(p,best)>=TH) rem.push_back(p);
        lines.push_back(best); pts.swap(rem);
    }
    return lines;
}

static vector<vector<Point>> kmeans(const vector<Point>& pts, int k, int maxit=30){
    if(pts.empty()||k<=0) return {}; mt19937 rng(123); uniform_int_distribution<int> pick(0,(int)pts.size()-1);
    vector<Point> C(k); for(auto& c:C) c=pts[pick(rng)]; vector<vector<Point>> cls(k);
    for(int it=0; it<maxit; ++it){
        for(auto& v:cls) v.clear();
        for(const auto& p:pts){
            int bi=0; double bd=hypot(p.x-C[0].x,p.y-C[0].y);
            for(int i=1;i<k;++i){ double d=hypot(p.x-C[i].x,p.y-C[i].y); if(d<bd){ bd=d; bi=i; } }
            cls[bi].push_back(p);
        }
        bool ch=false;
        for(int i=0;i<k;++i){
            if(cls[i].empty()) continue; Point nc=centroid(cls[i]);
            if(hypot(nc.x-C[i].x,nc.y-C[i].y)>1e-4) ch=true; C[i]=nc;
        }
        if(!ch) break;
    }
    return cls;
}

static vector<Line> findLinesPCA(const vector<Point>& pts){
    int k = min(5, max(2, (int)round(clamp01((pts.size()-1)/20.0)*3.0)+2));
    auto groups = kmeans(pts,k); vector<Line> lines;
    for(auto& g:groups){ if((int)g.size()<8) continue; Line L=fitLineLeastSquares(g); L.inlier_points=g; lines.push_back(L); }
    return lines;
}

static vector<Intersection> allIntersections(const vector<Line>& lines){
    vector<Intersection> v;
    for(size_t i=0;i<lines.size();++i)
        for(size_t j=i+1;j<lines.size();++j){
            Point P; if(!lineIntersect(lines[i],lines[j],P)) continue;
            v.push_back({P, angleBetween(lines[i],lines[j]), (int)i,(int)j});
        }
    return v;
}

static void generateGnuplotScript(const vector<Point>& pts, const vector<Line>&  lines,
                                  const vector<Intersection>& inters, const optional<Intersection>& real_hit)
{
    { ofstream f("all_points.dat"); for(const auto& p:pts) f<<p.x<<" "<<p.y<<"\n"; }
    { ofstream f("robot.dat"); f<<"0 0\n"; }

    ofstream f_lbl("cluster_labels.dat"), f_end("endpoints.dat");
    for(size_t i=0;i<lines.size();++i){
        ofstream f("line_"+to_string(i)+".dat");
        for(const auto& p:lines[i].inlier_points) f<<p.x<<" "<<p.y<<"\n";
        Point C=centroid(lines[i].inlier_points); f_lbl<<C.x<<" "<<C.y<<" \"d"<<i<<"\"\n";
        Point O,dir; double tmin,tmax; segmentParams(lines[i], lines[i].inlier_points, tmin,tmax, O,dir);
        Point E1{O.x + tmin*dir.x, O.y + tmin*dir.y}, E2{O.x + tmax*dir.x, O.y + tmax*dir.y};
        f_end<<E1.x<<" "<<E1.y<<"\n"<<E2.x<<" "<<E2.y<<"\n\n";
    }
    f_lbl.close(); f_end.close();

    { ofstream f("intersections.dat"); for(const auto& k:inters) f<<k.point.x<<" "<<k.point.y<<"\n"; }

    if(real_hit.has_value()){
        auto& k=*real_hit; double x=k.point.x, y=k.point.y, d=hypot(x,y);
        { ofstream f("label_angle.dat"); ostringstream s; s.setf(ios::fixed); s<<setprecision(0)<<k.angle_degrees<<"° (d"<<k.line1_index<<"∩d"<<k.line2_index<<")"; f<<x<<" "<<y<<" \""<<s.str()<<"\"\n"; }
        { ofstream f("vector.dat"); f<<"0 0 "<<x<<" "<<y<<"\n"; }
        { ofstream f("label_dist.dat"); ostringstream s; s.setf(ios::fixed); s<<setprecision(2)<<d<<"m"; f<<x*0.55<<" "<<y*0.55<<" \""<<s.str()<<"\"\n"; }
    }

    double yaw = YAW_DEG * PI/180.0;
    double half = (FOV_DEG*0.5) * PI/180.0;
    double ax = FOV_RANGE * cos(yaw - half), ay = FOV_RANGE * sin(yaw - half);
    double bx = FOV_RANGE * cos(yaw + half), by = FOV_RANGE * sin(yaw + half);

    static const char* C[]={"'#1f77b4'","'#ff7f0e'","'#2ca02c'","'#9467bd'","'#d62728'"};

    ofstream gp("plot.gp");
    gp <<
R"(set term wxt size 1200,750 title 'LIDAR Gorsellestirme';
set size ratio -1;
set grid lc rgb '#d0d0d0';
set border lc rgb '#606060';
set tmargin 5; set rmargin 24; set key spacing 1.2;
set xlabel 'X (m)'; set ylabel 'Y (m)';
set object circle at 0,0 size 1 fc rgb '#000000' fs transparent solid 0.06 noborder;
set object circle at 0,0 size 2 fc rgb '#000000' fs transparent solid 0.05 noborder;
set object circle at 0,0 size 3 fc rgb '#000000' fs transparent solid 0.04 noborder;
)";

    gp << "set object 100 polygon from 0,0 to "
       << ax << "," << ay << " to " << bx << "," << by
       << " fc rgb '#000000' fs transparent solid 0.06 noborder\n";

    if(real_hit.has_value()){
        auto& k=*real_hit;
        gp << "set arrow 10 from 0,0 to "<<k.point.x<<","<<k.point.y<<" nohead lc rgb 'red' dt 2 lw 3\n";
    }

    gp << "plot \\\n";
    gp << "  'all_points.dat' with points pt 7 ps 0.55 lc rgb '#c7d3e0' title 'Gecerli Noktalar',\\\n";
    gp << "  'robot.dat'      with points pt 2 ps 2    lc rgb 'red'      title 'Robot (0,0)',\\\n";
    for(size_t i=0;i<lines.size();++i){
        const char* col=C[i%5];
        gp << "  'line_"<<i<<".dat' with points pt 7 ps 1.2 lc rgb "<<col
           <<" title 'd"<<i<<" (' . sprintf('%d',"<<(int)lines[i].inlier_points.size()<<") . ' nokta)',\\\n";
        gp << "  'line_"<<i<<".dat' with lines  lw 2   lc rgb "<<col<<" notitle,\\\n";
    }
    gp << "  'intersections.dat' with points pt 1 ps 2 lc rgb 'black' title 'Matematiksel Kesisimler',\\\n";
    gp << "  'cluster_labels.dat' using 1:2:3 with labels boxed tc rgb 'green' notitle,\\\n";
    gp << "  'endpoints.dat' with points pt 6 ps 1.6 lc rgb 'black' notitle";
    if(real_hit.has_value()){
        gp << ",\\\n  'label_angle.dat' using 1:2:3 with labels offset 0,1 tc rgb 'black' notitle,\\\n";
        gp << "  'label_dist.dat'  using 1:2:3 with labels tc rgb 'black' notitle";
    }
    gp << ";\n"
R"(set term pngcairo size 1400,900;
set output sprintf('lidar_%s.png', strftime('%Y%m%d_%H%M%S', time(0)));
replot; set output; set term wxt;)";
    gp.close();

    system("gnuplot -p plot.gp");
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(&cout);

    string mode;
    cout<<"URL'den mi yoksa yerel dosyadan mi calistirilsin? (url/dosya): "<<flush;
    if(!(cin>>mode)) return 0;

    string filename;
    if(mode=="url"){
        string url; cout<<"Lutfen .toml dosyasinin URL'sini girin: "<<flush; cin>>url;
#ifdef _WIN32
        string cmd = "powershell -Command \"Invoke-WebRequest -Uri '" + url + "' -OutFile 'lidar_tmp.toml'\"";
#else
        string cmd = "curl -L -o lidar_tmp.toml " + url;
#endif
        cout<<"Indirme baslatiliyor...\n"; if(system(cmd.c_str())!=0){ cerr<<"Indirme basarisiz.\n"; return 1; }
        filename="lidar_tmp.toml";
    }else{
        cout<<"Lutfen yerel dosyanin adini girin (or: lidar1.toml): "<<flush; cin>>filename;
    }

    cout<<"\nCalistirilan dosya: "<<filename<<"\n";

    LidarData d; readToml(filename,d);
    if(d.ranges.empty()){ cerr<<"Hata: ranges bos ya da yok.\n"; return 1; }

    int expected=(int)round((d.angle_max-d.angle_min)/d.angle_increment)+1;
    if(expected>0 && abs((int)d.ranges.size()-expected)>5)
        cout<<"Uyari: (angle araligi/increment) ~"<<expected<<", okunan "<<d.ranges.size()<<".\n";

    auto pts = lidarToPts(d);
    cout<<"Gecerli nokta sayisi: "<<pts.size()<<"\n";

    cout<<"Dogru tespiti icin hangi algoritma kullanilsin? (ransac/pca) [varsayilan: pca]: "<<flush;
    string algo; cin>>ws; getline(cin,algo); if(algo.empty()) algo="pca";
    for(char& c:algo) c=tolower(c);

    vector<Line> lines = (algo=="ransac") ? findLinesRANSAC(pts) : findLinesPCA(pts);
    cout<<(algo=="ransac"?"RANSAC":"PCA")<<" algoritmasi calisiyor...\n";
    cout<<"Toplam "<<lines.size()<<" dogru parcasi bulundu.\n";

    auto inters = allIntersections(lines);

    double tube=0.16;
    if(!pts.empty()){
        vector<double> nn; nn.reserve(min((size_t)500,pts.size()));
        for(size_t i=0;i<pts.size() && i<500;i++){
            double best=1e9;
            for(size_t j=0;j<pts.size();++j){ if(i==j) continue; best=min(best, hypot(pts[i].x-pts[j].x, pts[i].y-pts[j].y)); }
            nn.push_back(best);
        }
        if(!nn.empty()){ nth_element(nn.begin(), nn.begin()+nn.size()/2, nn.end()); double med=nn[nn.size()/2];
            tube=min(0.25, max(0.10, med*1.6)); }
    }

    const double MIN_ANGLE=60.0, INNER_OFFSET=0.10;
    optional<Intersection> real_showcase; int real_cnt=0;
    for(const auto& k: inters){
        bool in1=insideSegmentTube(k.point, lines[k.line1_index], lines[k.line1_index].inlier_points, INNER_OFFSET, tube);
        bool in2=insideSegmentTube(k.point, lines[k.line2_index], lines[k.line2_index].inlier_points, INNER_OFFSET, tube);
        cout<<"Kesisim d"<<k.line1_index<<" ∩ d"<<k.line2_index
            <<"  aci="<<fixed<<setprecision(1)<<k.angle_degrees<<" deg"
            <<"  nokta=("<<setprecision(3)<<k.point.x<<","<<k.point.y<<")"
            <<"  inside1="<<(in1?"yes":"no")<<" inside2="<<(in2?"yes":"no")
            <<"  => "<<(((k.angle_degrees>=MIN_ANGLE)&&in1&&in2)?"GERCEK":"DEGIL")<<"\n";
        if(!real_showcase.has_value() && k.angle_degrees>=MIN_ANGLE && in1 && in2) real_showcase=k;
        if(k.angle_degrees>=MIN_ANGLE && in1 && in2) ++real_cnt;
    }
    cout<<"Gercek kesisim (>="<<MIN_ANGLE<<" deg): "<<real_cnt<<" adet.\n";

    generateGnuplotScript(pts, lines, inters, real_showcase);
    return 0;
}
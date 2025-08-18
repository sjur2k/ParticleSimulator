#include <vector>
#include <random>
#include <cmath>
#include <limits>
#include <cstdio>
#include <stdexcept>
#include <unordered_map>
#include <fstream>
#include <algorithm>
using namespace std;


constexpr double epsilon = 1.0;
constexpr double m = 1.0;
constexpr double a = 1.0;
constexpr double dt = 0.001;
constexpr double r0 = 1.0;
constexpr double V0 = 0.0;
constexpr int N = 2;
constexpr double NaN = numeric_limits<double>::quiet_NaN();

random_device rd;
mt19937 gen(rd());
uniform_real_distribution<double> distrib(-1.0,1.0);
uniform_int_distribution<int> signDistrib(0,1);
const double seedGenerator = distrib(gen);

typedef struct{
    double x;
    double y;
}Position;

typedef struct{
    double x;
    double y;
}Velocity;

typedef struct{
    double x;
    double y;
}Force;

// Hash function
inline uint64_t hashKey(int cx, int cy){
    return (uint64_t(uint32_t(cx)) << 32) ^ uint64_t(uint32_t(cy)); // 4bytes corr to cx, then 4bytes corr to cy
}
double U(Position r1, Position r2){
    double d = sqrt((r2.x-r1.x)*(r2.x-r1.x)+(r2.y-r1.y)*(r2.y-r1.y));
    double dSoft = 0.01;
    d = sqrt(d*d+dSoft*dSoft);
    double U = epsilon*(pow((a/d),12)-2*pow((a/d),6));
    return U;
}
// Lennard-Jones Force
Force F(Position r1, Position r2){
    double d = sqrt((r2.x-r1.x)*(r2.x-r1.x)+(r2.y-r1.y)*(r2.y-r1.y));
    double dSoft = 0.01;
    d=sqrt(d*d+dSoft*dSoft); //Guarantee d>=10**-4
    vector<double> n = {(r2.x-r1.x)/d,(r2.y-r1.y)/d};
    double F = -12*epsilon/a*(pow(a/d,13)-pow(a/d,7));
    return Force{F*n[0],F*n[1]};
}

class Particle{
    private:
        Position r;
        Velocity v;
        Force f;

    public:
        Particle(double xPos, double yPos): r({xPos,yPos}){
            double randN = distrib(gen);
            double randSign = (signDistrib(gen)==0) ? -1.0 : 1.0;
            v.x = V0*randN; // Already has random sign
            v.y = V0*randSign*sqrt(1-randN*randN);
            f = {0.0, 0.0};
        }
        Position    getPos(){return r;}
        Velocity    getVel(){return v;}
        Force       getFor(){return f;}
        void        setPos(Position nextR){r = nextR;}
        void        setVel(Velocity nextV){v = nextV;}
        void        setFor(Force prevF){f = prevF;}
};

class ParticleCluster{
    private:
        int N;
        vector<Particle> particles;
        unordered_map<uint64_t, vector<int>> grid;
        double cellSize = 1.5*r0;
        vector<vector<Force>> fCache;
    public:
        ParticleCluster(int N){ // for now: square equidistant (r0) lattice
            if (N<1){
                throw invalid_argument("Particle number must be at least 1");
            }
            this->N = N;
            fCache.assign(N, std::vector<Force>(N, {NaN, NaN}));
            particles.reserve(N);
            int rootN = int(floor(sqrt(N)));
            int placed = 0;
            for (int i=0; i<=rootN && placed < N; i++){
                for (int j=0; j<=rootN && placed < N; j++){
                    particles.emplace_back(Particle(r0*i, r0*j));
                    placed++;
                }
            }
            updateGrid();
        };
        void updateGrid(){
            grid.clear();
            for (int i = 0; i < particles.size(); i++){
                Position r = particles[i].getPos();
                int cx = int(floor(r.x/cellSize));
                int cy = int(floor(r.y/cellSize));
                grid[hashKey(cx,cy)].push_back(i);
            }
        }
        void resetCache() {
            for (auto &row : fCache) {
                std::fill(row.begin(), row.end(), Force{NaN, NaN});
            }
        }

        vector<int> findNeighbors(int i){
            Position r = particles[i].getPos();
            vector<int> indexBucket;
            int cx = int(std::floor(r.x / cellSize));
            int cy = int(std::floor(r.y / cellSize));
            for (int dx = -1; dx <= 1; dx++){
                for(int dy = -1; dy <= 1; dy++){
                    auto it = grid.find(hashKey(cx+dx,cy+dy));
                    if (it==grid.end()) continue;
                    const auto& subBucket = it->second;
                    indexBucket.insert(indexBucket.end(), subBucket.begin(), subBucket.end());
                }
            }
            return indexBucket;
        }
        vector<Force> calcForces(){
            const size_t num = particles.size();
            vector<Force> netForces(num,Force{0.0,0.0});
            resetCache();
            for(size_t i = 0; i < num; i++){
                Position r = particles[i].getPos();
                vector<int> indexBucket = findNeighbors(i);
                for (int& j : indexBucket){
                    if(i == j){
                        continue;
                    }
                    if (!isnan(fCache[i][j].x)){
                        netForces[i].x += fCache[i][j].x;
                        netForces[i].y += fCache[i][j].y;
                    } else {
                        Force fij = F(r,particles[j].getPos());
                        fCache[i][j] = fij;
                        fCache[j][i] = Force{-fij.x,-fij.y};
                        netForces[i].x += fij.x;
                        netForces[i].y += fij.y;
                    }
                }
            }
            return netForces;
        }
        vector<Position> getPositions(){
            vector<Position> out;
            out.reserve(int(particles.size()));
            for(Particle& p: particles){
                out.emplace_back(p.getPos());
            }
            return out;
        }
        double getEnergy(){
            double E = 0.0;
            for(size_t i = 0; i < N; i++){
                Velocity v = particles[i].getVel();
                Position r = particles[i].getPos();
                vector<int> indexBucket = findNeighbors(i);
                vector<int> finished;
                // Kinetic
                E += 0.5*m*(v.x*v.x + v.y*v.y);
                for(int& index : indexBucket){
                    if(int(i) != index && find(finished.begin(), finished.end(), index) == finished.end()){
                    // Potential contribution from nearby particles
                    E += U(r,particles[index].getPos());
                    }
                }
                finished.emplace_back(int(i));
            }
            return E;
        }
        void timeStep(){
            vector<Force> newForces = calcForces();
            for (size_t i = 0; i < particles.size(); i++){
                Position r = particles[i].getPos();
                Velocity v = particles[i].getVel();
                Force oldF = particles[i].getFor();
                Force newF = newForces[i];
                particles[i].setPos(Position{
                    r.x + v.x*dt + 0.5*oldF.x*dt*dt/m,
                    r.y + v.y*dt + 0.5*oldF.y*dt*dt/m
                });
                updateGrid();
                particles[i].setVel(Velocity{
                    v.x + (oldF.x+newF.x)*dt/(2*m),
                    v.y + (oldF.y+newF.y)*dt/(2*m)
                });
                particles[i].setFor(newF);
            }
        }
};

int main(){
    const int simSteps = 1000;
    const int N = 2;
    ParticleCluster cluster(N);
    vector<Position> initialPositions = cluster.getPositions();
    vector<vector<Position>> particleLocations;
    particleLocations.reserve(simSteps+1);
    particleLocations.emplace_back(initialPositions);
    for (int i = 1; i <= simSteps; ++i) {
        particleLocations.emplace_back();
        particleLocations.back().reserve(N);
    }
    vector<double> E;
    E.reserve(N);
    // SIMULATION LOOP
    for(int i = 0; i < simSteps; i++){
        cluster.timeStep();
        particleLocations.emplace_back(cluster.getPositions());
        E.emplace_back(cluster.getEnergy());
    }

    // SAVE DATA FOR PLOTTING IN PYTHON
    ofstream out("locationData.bin",ios::binary);
    for(const auto& timeStep : particleLocations){
        out.write(reinterpret_cast<const char*>(timeStep.data()),
        timeStep.size()*sizeof(Position));
    }
    for(const auto& timeStep : E){
        out.write(reinterpret_cast<const char*>(&timeStep), sizeof(double));
    }
}
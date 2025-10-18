
#include "particle.hpp"

using namespace std;

int main()
{
    Particle p(1.0, 1.0,
               {1.0, 1.0, 1.0},
               {1.0, 1.0, 1.0});
    
    cout << p;
}

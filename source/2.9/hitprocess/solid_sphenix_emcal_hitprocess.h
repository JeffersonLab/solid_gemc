#ifndef SOLID_SPHENIX_EMCAL_HITPROCESS_H
#define SOLID_SPHENIX_EMCAL_HITPROCESS_H 1

// gemc headers
#include "HitProcess.h"

// sPHENIX EMCal blocks as the SoLID forward-angle EC (geometry/ec_FA_sPHENIX_EMCal).
// Sensitive volume: the fiber cores. Core identifiers "sphSEC ncopy 0 sphBLK ncopy 0 sphFIB ncopy 0" read the copy
// numbers of the sector box (1-56), the block in its sector (1-96) and the fiber clad (10000*tower + sPHENIX fiber id).
// processID keeps only the tower (1-4) of the fiber level, so all steps in the fibers of one tower form one hit.
// Output id = 10000*sector + 10*block + tower.
class solid_sphenix_emcal_HitProcess : public HitProcess
{
public:

	~solid_sphenix_emcal_HitProcess(){;}

	// - integrateDgt: returns digitized information integrated over the hit
	map<string, double> integrateDgt(MHit*, int);

	// - multiDgt: returns multiple digitized information / hit
	map< string, vector <int> > multiDgt(MHit*, int);

	// - charge: returns charge/time digitized information / step
	virtual map< int, vector <double> > chargeTime(MHit*, int);

	// - voltage: returns a voltage value for a given time. The input are charge value, time
	virtual double voltage(double, double, double);

	// The pure virtual method processID returns a (new) identifier
	// containing hit sharing information
	vector<identifier> processID(vector<identifier>, G4Step*, detector);

	// creates the HitProcess
	static HitProcess *createHitClass() {return new solid_sphenix_emcal_HitProcess;}

	// - electronicNoise: returns a vector of hits generated / by electronics.
	vector<MHit*> electronicNoise();

private:
	double par(const string& name);   // gemc parameter (__parameters file); exits if missing
};

#endif

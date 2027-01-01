#ifndef SOLID_STAR_FECAL_HITPROCESS_H
#define SOLID_STAR_FECAL_HITPROCESS_H 1

// gemc headers
#include "HitProcess.h"

// STAR FCS ECal towers as the SoLID large-angle EC (geometry/ec_LA_STAR_FECal).
// Sensitive volume: the scintillator stack of one tower (lead and paper are non-sensitive daughters), placed
// as a CopyOf the first tower with its own identifier "id manual <1000*module + 10*tower>".
// All steps in one tower carry the one id and form one hit. Output id = that id.
class solid_star_fecal_HitProcess : public HitProcess
{
public:

	~solid_star_fecal_HitProcess(){;}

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
	static HitProcess *createHitClass() {return new solid_star_fecal_HitProcess;}

	// - electronicNoise: returns a vector of hits generated / by electronics.
	vector<MHit*> electronicNoise();

private:
	double par(const string& name);   // gemc parameter (__parameters file); exits if missing
};

#endif

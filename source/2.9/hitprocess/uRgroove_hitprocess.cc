// gemc headers
#include "uRgroove_hitprocess.h"
#include "uRgroove_strip.h"

// geant4 headers
#include "G4FieldManager.hh"
#include "G4Field.hh"
#include "G4CachedMagneticField.hh"
#include "CLHEP/Vector/ThreeVector.h"
#include "G4Trap.hh"
#include "G4Box.hh"
#include "G4IntersectionSolid.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>


// CLHEP units
#include "CLHEP/Units/PhysicalConstants.h"
using namespace CLHEP;

// ccdb
#include <CCDB/Calibration.h>
#include <CCDB/Model/Assignment.h>
#include <CCDB/CalibrationGenerator.h>
using namespace ccdb;

static uRgrooveConstants initializeuRgrooveConstants(int runno, string digiVariation = "default", string digiSnapshotTime = "no", bool accountForHardwareStatus = false)
{
	// all these constants should be read from CCDB
	uRgrooveConstants urgrooveC;
	
	// do not initialize at the beginning, only after the end of the first event,
	// with the proper run number coming from options or run table
	if(runno == -1) return urgrooveC;
	string timestamp = "";
	if(digiSnapshotTime != "no") {
		timestamp = ":"+digiSnapshotTime;
	}
	
	// database
	urgrooveC.runNo = runno;
	urgrooveC.date       = "2022-08-23";
	if(getenv ("CCDB_CONNECTION") != nullptr)
		urgrooveC.connection = (string) getenv("CCDB_CONNECTION");
	else
		urgrooveC.connection = "mysql://clas12reader@clasdb.jlab.org/clas12";
	
	/*
	 unique_ptr<Calibration> calib(CalibrationGenerator::CreateCalibration(fmtc.connection));
	 vector<vector<double> > data;
	 //Load the geometrical constant for all layers
	 sprintf(fmtc.database,"/geometry/uRgroove/uRgroove_global:%d:%s%s", fmtc.runNo, digiVariation.c_str(), timestamp.c_str());
	 data.clear(); calib->GetCalib(data,uRgroove.database);
	 // all dimensions are in mm
	 */
	// Compact readout; angles are set per sensitive solid in processID.
    for (int i=0;i<3;++i) urgrooveC.number_strip_chamber[i]=256;
    urgrooveC.number_of_strip=256;
    urgrooveC.stripU_stereo_angle=-90;
    urgrooveC.stripV_stereo_angle=0;
    urgrooveC.stripU_pitch=urgrooveC.stripV_pitch=0.4;
    for (int i=0;i<4;++i) {
        urgrooveC.stripU_width[i]=urgrooveC.stripV_width[i]=0.2;
        urgrooveC.stripU_width_proto[i]=urgrooveC.stripV_width_proto[i]=0.2;
    }
    urgrooveC.fano=0.18;
    urgrooveC.threshold_fC=0.0;
    urgrooveC.w_i=25; //ionization potential assumed to be 25 eV
	urgrooveC.sigma_td= 0.5;         // effective value to take into account transverse diffusion + charge dispersion
	urgrooveC.nb_sigma = 5;            // Number of sigma to study around the closest strip
	urgrooveC.gain =1E4;
	
	// drift velocity
	urgrooveC.v_drift = 5E-3; // velocity drift [cm/ns]
	urgrooveC.sigma_time = 20; // time resolution 20 ns
	
	return urgrooveC;
}




map<string, double>uRgroove_HitProcess :: integrateDgt(MHit* aHit, int hitn)
{
	map<string, double> dgtz;
	vector<identifier> identity = aHit->GetId();
	rejectHitConditions = false;
	writeHit = true;

	//uRgrooveConstants uRgrooveC;
	trueInfos tInfos(aHit);
        dgtz["hitn"]      = hitn;
        dgtz["sector"]    = identity[1].id;
        dgtz["layer"]     = identity[3].id;
        dgtz["component"] = identity[4].id;	
	
    // Assumes GEMC applies id_sharing to tInfos.eTot before integration.
    const double electrons = uRgrooveC.gain*tInfos.eTot/eV/uRgrooveC.w_i;
    const double charge_fC = electrons*1.602176634e-4;
    dgtz["ADC_ADC"] = std::round(electrons);
    dgtz["ADC_time"] = identity[4].time;
    if (identity[4].id < 1 || identity[4].id > uRgrooveC.number_of_strip ||
        electrons <= 0 || charge_fC < uRgrooveC.threshold_fC) {
        rejectHitConditions = true;
        dgtz["ADC_ADC"] = 0;
    }
	dgtz["ADC_ped"]   = 0;
	
//	cout<<dgtz["sector"]<<" "<<dgtz["layer"]<<" "<<dgtz["component"]<<" "<<dgtz["ADC_ADC"]<<endl;
	
	// define conditions to reject hit
	if (rejectHitConditions) {
		writeHit = false;
	}

	return dgtz;
	
}

vector<identifier> uRgroove_HitProcess::processID(vector<identifier> id, G4Step* aStep, detector Detector)
{
    vector<identifier> yid;
    uRgroove_strip URgroove_strip;

    // Local coordinates of the hit in the sensitive gas volume
    G4ThreeVector xyz = aStep->GetPostStepPoint()->GetPosition();
    G4ThreeVector lxyz =
        aStep->GetPreStepPoint()
             ->GetTouchableHandle()
             ->GetHistory()
             ->GetTopTransform()
             .TransformPoint(xyz);

    // XY uses rectangular solids; UV uses the Boolean intersection
    // in urgroove_geometry_updated.pl. Local axes must be preserved.
    G4VSolid* solid = aStep->GetPreStepPoint()->GetTouchableHandle()->GetSolid();
    auto* trap = dynamic_cast<G4Trap*>(solid);
    auto* box = dynamic_cast<G4Box*>(solid);
    const bool uv = dynamic_cast<G4IntersectionSolid*>(solid) != nullptr;
    if (!trap && !box && !uv) return yid;
    uRgrooveConstants c = uRgrooveC;
    c.Zhalf = trap ? trap->GetZHalfLength() : (box ? box->GetZHalfLength() : 1.5*mm);
    // UV provisional: symmetric stereo and U/V assignment pending confirmation.
    c.stripU_stereo_angle = uv ? -13.0 : -90.0;
    c.stripV_stereo_angle = uv ?  13.0 :   0.0;
    const double depe = aStep->GetTotalEnergyDeposit();
    if (!(depe > 0)) return yid;
    const double time = aStep->GetPostStepPoint()->GetGlobalTime();
    const double charge = uRgroove_strip::SampleCharge(depe,c);
    if (!(charge > 0)) return yid;
    const double expected = c.gain*depe/eV/c.w_i;
    for (int layer=1;layer<=2;++layer) {
        c.get_strip_info(layer==1 ? "strip_u" : "strip_v",false);
        const auto hits = URgroove_strip.FindStripWithCharge(lxyz,charge,c,time);
        for (const auto& hit : hits) {
            for (auto this_id : id) {
                if (this_id.name=="layer") this_id.id=layer;
                if (this_id.name=="component") {
                    this_id.id=hit.numberID;
                    this_id.time=hit.time;
                }
                this_id.id_sharing=hit.weight/expected;
                yid.push_back(this_id);
            }
        }
    }
    return yid;
}

// - electronicNoise: returns a vector of hits generated / by electronics.
vector<MHit*> uRgroove_HitProcess :: electronicNoise()
{
	vector<MHit*> noiseHits;
	
	// first, identify the cells that would have electronic noise
	// then instantiate hit with energy E, time T, identifier IDF:
	//
	// MHit* thisNoiseHit = new MHit(E, T, IDF, pid);
	
	// push to noiseHits collection:
	// noiseHits.push_back(thisNoiseHit)
	
	return noiseHits;
}

// - charge: returns charge/time digitized information / step
map< int, vector <double> > uRgroove_HitProcess :: chargeTime(MHit* aHit, int hitn)
{
	map< int, vector <double> >  CT;
	
	return CT;
}

// - voltage: returns a voltage value for a given time. The inputs are:
// charge value (coming from chargeAtElectronics)
// time (coming from timeAtElectronics)
double uRgroove_HitProcess :: voltage(double charge, double time, double forTime)
{
	return 0.0;
}

map< string, vector <int> >  uRgroove_HitProcess :: multiDgt(MHit* aHit, int hitn)
{
	map< string, vector <int> > MH;
	
	return MH;
}

void uRgroove_HitProcess::initWithRunNumber(int runno)
{
	string digiVariation    = gemcOpt.optMap["DIGITIZATION_VARIATION"].args;
	string digiSnapshotTime = gemcOpt.optMap["DIGITIZATION_TIMESTAMP"].args;
	
	if(uRgrooveC.runNo != runno) {
		cout << " > Initializing " << HCname << " digitization for run number " << runno << endl;
		uRgrooveC = initializeuRgrooveConstants(runno, digiVariation, digiSnapshotTime, accountForHardwareStatus);
		uRgrooveC.runNo = runno;
	}
}



// this static function will be loaded first thing by the executable
uRgrooveConstants uRgroove_HitProcess::uRgrooveC = initializeuRgrooveConstants(1);












// gemc headers
#include "uRgroove_strip.h"
#include "Randomize.hh"
#include "G4Poisson.hh"
#include "G4SystemOfUnits.hh"
#include <iostream>
#include <cmath>
#define _USE_MATH_DEFINES

// Approximate Fano model: binomial with p ~ 1-F, mixed with
// stochastic rounding of the trial count to preserve the mean.
// At very low mean the integer variance cannot always equal F*mean.
double uRgroove_strip::SampleCharge(double Edep, const uRgrooveConstants& c)
{
    const double mu = Edep/eV/c.w_i;
    if (!(mu > 0)) return 0;
    const double p = 1.0-c.fano;
    const double trials = mu/p;
    double n = std::floor(trials);
    if (G4UniformRand() < trials-n) n += 1;
    const double primary = n > 0 ? CLHEP::RandBinomial::shoot(n,p) : 0;
    return primary > 0 ? G4Poisson(primary*c.gain) : 0;
}

vector<uRgroove_strip_found> uRgroove_strip::FindStrip(G4ThreeVector xyz, double Edep, uRgrooveConstants c, double time, bool isProto)
{
    (void)isProto;
    return FindStripWithCharge(xyz, SampleCharge(Edep,c), c, time);
}

vector<uRgroove_strip_found> uRgroove_strip::FindStripWithCharge(G4ThreeVector xyz, double charge, uRgrooveConstants c, double time)
{
    vector<uRgroove_strip_found> out;
    if (!(charge > 0)) return out;
    const double theta = c.get_stereo_angle()*deg;
    const double s = xyz.y()*std::cos(theta)-xyz.x()*std::sin(theta);
    const double pitch = c.get_strip_pitch()*mm;
    const double half = 0.5*c.number_of_strip*pitch;
    const int strip = static_cast<int>(std::floor((s+half)/pitch))+1;
    if (strip < 1 || strip > c.number_of_strip) return out;
    uRgroove_strip_found hit;
    hit.numberID = strip;
    hit.weight = charge;
    hit.time = time + std::abs((xyz.z()+c.Zhalf)/cm)/c.v_drift
               + G4RandGauss::shoot(0.,c.sigma_time);
    out.push_back(hit);
    return out;
}

double uRgroove_strip::Weight_td(int strip, double x, double y, double z, uRgrooveConstants uRgroovec, bool isProto){
	double wght;
	if(Build_strip(strip, uRgroovec)){
	 wght=( erf((strip_y+uRgroovec.get_strip_width(strip, isProto)/2.-y)/uRgroovec.sigma_td/sqrt(2))-erf((strip_y-uRgroovec.get_strip_width(strip, isProto)/2.-y)/uRgroovec.sigma_td/sqrt(2)))*
			 (erf((strip_x+strip_length/2.-x)/uRgroovec.sigma_td/sqrt(2))-erf((strip_x-strip_length/2.-x)/uRgroovec.sigma_td/sqrt(2)))/2./2.;
	 if (wght<0) wght=-wght;
	}else{
		wght =-1;
	}
	return wght;
}

bool uRgroove_strip::Build_strip(int strip, uRgrooveConstants uRgroovec ){
	
	//strip straight line -> y = mx +c;
	double m = tan(M_PI*uRgroovec.get_stereo_angle()/180);
	double c = strip*uRgroovec.get_strip_pitch()/cos(M_PI*uRgroovec.get_stereo_angle()/180);

   // Trapezoid coordinates
	G4ThreeVector A = {-uRgroovec.Xhalf_base, -uRgroovec.Yhalf, uRgroovec.Zhalf};
	G4ThreeVector B =  {uRgroovec.Xhalf_base, -uRgroovec.Yhalf, uRgroovec.Zhalf};
	G4ThreeVector C = {-uRgroovec.Xhalf_Largebase, uRgroovec.Yhalf, uRgroovec.Zhalf};
	G4ThreeVector D =  {uRgroovec.Xhalf_Largebase, uRgroovec.Yhalf, uRgroovec.Zhalf};
	


	// C-------------D //
	//  -------------  //
	//   -----------   //
	//    A-------B   //
	// Intersection points between strip straight line and Trapezoid straight lines
	
	G4ThreeVector AB_strip = intersectionPoint(m,c,A,B);
	G4ThreeVector BD_strip = intersectionPoint(m,c,B,D);
	G4ThreeVector CD_strip = intersectionPoint(m,c,C,D);
	G4ThreeVector AC_strip = intersectionPoint(m,c,A,C);
	
	vector< G4ThreeVector> strip_points ; // intersection point between strip and the trapezoid sides;
	
	// geometrical characteristic
	double length_strip=0;
	G4ThreeVector first_point;
	G4ThreeVector second_point;
	
	// check if the intersection point is on the segment defined by two points (i.e A and B)
	
	 if(uRgroovec.get_strip_kind()=="strip_v"){

		if(pointOnsegment(AC_strip, A, C)) {
			first_point=AC_strip;
			if(pointOnsegment(BD_strip, B, D)) second_point = BD_strip;
			if(pointOnsegment(CD_strip, C, D)) second_point = CD_strip;
			
		}else if(pointOnsegment(AB_strip, A, B)){
			first_point=AB_strip;
			
			if(pointOnsegment(BD_strip, B, D)) second_point = BD_strip;
			if(pointOnsegment(CD_strip, C, D)) second_point = CD_strip;
			
		}else{
			return false;
		}
	}
	
	
	
	 if(uRgroovec.get_strip_kind()=="strip_u"){

		if(pointOnsegment(BD_strip, B, D)){
			first_point=BD_strip;
			
			if(pointOnsegment(AC_strip, A, C)) second_point = AC_strip;
			if(pointOnsegment(CD_strip, C, D)) second_point = CD_strip;
		}else if (pointOnsegment(AB_strip, A, B)){
			first_point=AB_strip;
			if(pointOnsegment(AC_strip, A, C)) second_point = AC_strip;
			if(pointOnsegment(CD_strip, C, D)) second_point = CD_strip;
		}else{
			return false;
		}
		
	}
	
	length_strip = cal_length(first_point, second_point);
	
	strip_length = length_strip;
	strip_endpoint1 = first_point;
	strip_endpoint2 = second_point;


	G4ThreeVector strip_endpoint1_stripFrame = change_of_coordinates(strip_endpoint1, uRgroovec );
	G4ThreeVector strip_endpoint2_stripFrame = change_of_coordinates(strip_endpoint2, uRgroovec );
	
	strip_y = strip_endpoint1_stripFrame.y();
	strip_x = (strip_endpoint1_stripFrame.x() + strip_endpoint2_stripFrame.x())/2;
	
/*
	cout << "strip: "<<strip<< endl;
	cout << strip_endpoint1.x()<< " "<< strip_endpoint1.y()<<" "<<endl;
	cout << strip_endpoint2.x()<< " "<< strip_endpoint2.y()<<" "<<endl;
	cout <<"done"<<endl;
*/

	return true;
}

G4ThreeVector uRgroove_strip::change_of_coordinates( G4ThreeVector A, uRgrooveConstants uRgroovec){
	
	G4ThreeVector XYZ;
	XYZ.setX(A.x()*cos(M_PI*uRgroovec.get_stereo_angle()/180) + A.y()*sin(M_PI*uRgroovec.get_stereo_angle()/180));
    XYZ.setY(A.y()*cos(M_PI*uRgroovec.get_stereo_angle()/180) - A.x()*sin(M_PI*uRgroovec.get_stereo_angle()/180));
	XYZ.setZ(A.z());
	
	return XYZ;
}

G4ThreeVector uRgroove_strip::intersectionPoint(double m, double c, G4ThreeVector A, G4ThreeVector B){
	
	G4ThreeVector XY;
	double mT = (B.y()-A.y())/(B.x()-A.x());
	double cT = -mT*A.x()+A.y();
	
	XY.setX((cT-c)/(m-mT));
	XY.setY( m*XY.x() +c);
	XY.setZ(A.z());
	


	return XY;
	
}

bool uRgroove_strip::pointOnsegment(G4ThreeVector X, G4ThreeVector A, G4ThreeVector B){
	
	
	if((X.x()>= fmin(A.x(), B.x())) && (X.x()<=fmax(A.x(), B.x()))&&(X.y()>=fmin(A.y(), B.y())) && (X.y()<=fmax(A.y(), B.y()))){
		
		return true;
	}else{
		return false;
	}
}

double uRgroove_strip::cal_length(G4ThreeVector A, G4ThreeVector B){
	double length=0;
	length = sqrt(pow((A.x()-B.x()),2) + pow((A.y()-B.y()),2)) ;
	return length;
}

double uRgroove_strip::GetBinomial(double n, double p){
	double answer;
	answer=CLHEP::RandBinomial::shoot(n,p);
	//Very bad method when n=0 or p close to 0 or 1... return easily -1 in these case.
	//So need to help in the limit condition
	if (answer==-1){
		answer=n;
		if (p==0) answer=0;
	}
	return answer;
}

int uRgroove_strip::Number_of_strip(uRgrooveConstants uRgroovec){
	
	int N;
	// C-------------D //
	//  -------------  //
	//   -----------   //
	//    A-------B   //
	
	/*** number of strip in AB***/
	
	int n_AB = abs(2*uRgroovec.Xhalf_base/(uRgroovec.stripU_pitch/sin(M_PI*uRgroovec.get_stereo_angle()/180)));

	/** number of strip in CA **/
	double AC = sqrt((pow((uRgroovec.Xhalf_base-uRgroovec.Xhalf_Largebase),2) + pow((uRgroovec.Yhalf+uRgroovec.Yhalf),2)));
    double theta = acos(2*uRgroovec.Yhalf/(AC));
	int n_AC = AC/(uRgroovec.stripU_pitch/cos(theta-abs(M_PI*uRgroovec.get_stereo_angle())/180));

	N = n_AB + n_AC+1;
    return N;
}

int uRgroove_strip::strip_id(int i, uRgrooveConstants uRgroove ){
	int ID = 0;
	
	ID = Number_of_strip(uRgroove)/2+i;
	
	return ID;
	
}



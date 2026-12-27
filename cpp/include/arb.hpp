#pragma once
#include <iostream>
#include <functional>
#include <cmath>
#include <stdexcept>
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb.h>
#include <flint/fmpz.h>
#include "int_op.hpp"
#include <complex>
#include <numeric>
#include <string>
#include <type_traits>
#include <concepts>
inline const int precD=std::numeric_limits<double>::digits10;
extern int gprec;

// RAII wrapper for arb_t: every operation is done at the global precision gprec
class Arb {
  private:
    arb_t x;
  public:
    //constructors
    Arb() {arb_init(x);}
    Arb(double d) {
      arb_init(x);
      arb_set_d(x,d);
    }
    Arb(double d,int prec) {
      arb_init(x);
      arb_set_d(x,d);
      mag_t err; mag_init(err); mag_set_d(err,std::pow(10,-prec));
      arb_add_error_mag(x,err);
      mag_clear(err);
    }
    Arb(const std::string& s,long prec=gprec) {
      arb_init(x);
      if(arb_set_str(x,s.c_str(),prec)!=0) {
        arb_clear(x);
        throw std::runtime_error("invalid string for arb_t");
      }
    }
    Arb(int i) {
      arb_init(x);
      arb_set_si(x,i);
    }
    Arb(Int i) {
      arb_init(x);
      arb_set_fmpz(x,i.cref());
    }

    //copy constructors
    Arb(const Arb& other) {
      arb_init(x); arb_set(x,other.x);
    }
    //move constructor
    Arb(Arb&& other) {
      arb_init(x); arb_swap(x,other.x);
    }
    //Destructor
    ~Arb() {arb_clear(x);}

    //Assignment operator
    //Copy assignment
    Arb& operator=(const Arb& other) {
      if(this!=&other) {
        arb_set(x,other.x);
      }
      return *this;
    }
    //Move assignment
    Arb& operator=(Arb&& other) noexcept {
      if(this!=&other) {
        arb_swap(x,other.x);
      }
      return *this;
    }
    //Accessor
    arb_t& ref() {return x;}
    const arb_t& cref() const {return x;}

    Arb err() {
      Arb y;
      arb_get_rad_arb(y.ref(),x);
      return y;
    };
    Arb rel_err() {
      Arb y; Arb z;
      arb_get_rad_arb(y.ref(),x);
      arb_get_mid_arb(z.ref(),x);
      arb_div(y.ref(),y.cref(),z.cref(),gprec);
      return y;
    };
    //Utility functions
    void set(double d) noexcept { arb_set_d(x,d);}
    void set(const std::string & s, long prec=gprec) {
      if(arb_set_str(x,s.c_str(),prec)!=0) {
        throw std::runtime_error("Invalid string for arb_t");
      }
    }
    void add_err(const std::string y) {
      arb_add_error(x,Arb(y).cref());
    }
    //print to stdout
    void print() const { arb_print(x); std::cout<<std::endl;}
    void show(long prec=gprec) const {arb_printn(x,gprec,0); std::cout<<std::endl;}

    //Convert to string
    std::string str(long digits=gprec) const {
      char* buf=arb_get_str(x,digits,ARB_STR_NO_RADIUS);
      std::string s(buf);
      flint_free(buf);
      return s;
    }

    //Arithmetic overloads
    Arb operator+(const Arb& rhs) const {
      Arb result;
      arb_add(result.x,x,rhs.x,gprec);
      return result;
    };
    Arb operator+(const int b) const {
      return (*this)+Arb(b);
    };
    Arb operator+(const Int b) const {
      return (*this)+Arb(b);
    };
    Arb operator+(const double b) const {
      return (*this)+Arb(b);
    };
    Arb operator-(const Arb& rhs) const {
      Arb result;
      arb_sub(result.x,x,rhs.x,gprec);
      return result;
    };
    Arb operator-(const int b) const {
      return (*this)-Arb(b);
    };
    Arb operator-(const Int b) const {
      return (*this)-Arb(b);
    };
    Arb operator-(const double b) const {
      return (*this)-Arb(b);
    };
    const Arb operator-() const {
      Arb result;
      arb_neg(result.x,x);
      return result;
    };

    Arb operator*(const Arb& rhs) const {
      Arb result;
      arb_mul(result.x,x,rhs.x,gprec);
      return result;
    }
    Arb operator*(const int b) const {
      return (*this)*Arb(b);
    };
    Arb operator*(const Int b) const {
      return (*this)*Arb(b);
    };
    Arb operator*(const double b) const {
      return (*this)*Arb(b);
    };

    Arb operator/(const Arb& rhs) const {
      Arb result;
      arb_div(result.x,x,rhs.x,gprec);
      return result;
    }
    Arb operator/(const int b) const {
      return (*this)/Arb(b);
    };
    Arb operator/(const Int b) const {
      return (*this)/Arb(b);
    };
    Arb operator/(const double b) const {
      return (*this)/Arb(b);
    };
    //Accumulations
    Arb& operator+=(const Arb& rhs) {
        arb_add(x, x, rhs.x, gprec);
        return *this;
    }
    Arb& operator-=(const Arb& rhs) {
        arb_sub(x, x, rhs.x, gprec);
        return *this;
    }
    Arb& operator*=(const Arb& rhs) {
        arb_mul(x, x, rhs.x, gprec);
        return *this;
    }
    Arb& operator/=(const Arb& rhs) {
        arb_div(x, x, rhs.x, gprec);
        return *this;
    }
    //Inequalities
    bool operator>(const Arb& rhs) const {
      return arb_gt(x,rhs.x);
    }
    bool operator<(const Arb& rhs) const {
      return arb_lt(x,rhs.x);
    }
    bool operator<=(const Arb& rhs) const {
      return !((*this)>rhs);
    }
    bool operator>=(const Arb& rhs) const {
      return !((*this)<rhs);
    }
    bool operator==(const Arb& rhs) const {
      return arb_overlaps(x,rhs.x);
    }
    bool operator!=(const Arb& rhs) const {
      return !((*this)==rhs);
    }

};
//Non-member arithmetic overloads
inline Arb operator+(int a, Arb rhs) {
  return rhs+a;
}
inline Arb operator+(Int a, Arb rhs) {
  return rhs+a;
}
inline Arb operator-(int a, Arb rhs) {
  return -(rhs-a);
}
inline Arb operator*(int a, Arb rhs) {
  return rhs*a;
}
inline Arb operator*(Int a, Arb rhs) {
  return rhs*a;
}
inline Arb operator/(int a, Arb rhs) {
  return (Arb(1)/rhs)*a;
}
inline Arb operator/(Int a, Arb rhs) {
  return (Arb(1)/rhs)*a;
}

//Some important Arbs
inline Arb zero(0); inline Arb one(1); inline Arb two(2); inline Arb three(3);
inline Arb Arb_pi() {
  Arb x(0);
  arb_const_pi(x.ref(),gprec);
  return x;
}
inline Arb arb_pi() {
  Arb x(0);
  arb_const_pi(x.ref(),gprec);
  return x;
}
inline Arb arb_nan() {
  Arb x(0); arb_indeterminate(x.ref());
  return x;
}
inline Arb eps() {
  Arb y(1);
  arb_mul_2exp_si(y.ref(),y.cref(),-gprec);
  return y;
}

//Some useful function
inline bool isnan(const Arb& x) {
  arf_t y; arf_init(y);
  arf_set(y,arb_midref(x.cref()));
  bool ret=arf_is_nan(y); arf_clear(y);
  return ret;
}
inline bool isinf(const Arb& x) {
  return !arb_is_finite(x.cref());
}
inline Arb sqrt(const Arb& x) {
  Arb ret; arb_sqrt(ret.ref(),x.cref(),gprec);
  return ret;
}
inline Arb cpow(Arb & a, int e) {
  if(e<0) std::cerr<<"Negative exponent"<<std::endl;
  Arb res=one;
  for(int i=1;i<=e;++i) {
    res= res*a;
  }
  return res;
}

//Trignometric functions using Arb
inline Arb sin(const Arb& x) {
  Arb ret; arb_sin(ret.ref(),x.cref(),gprec);
  return ret;
}
inline Arb cos(const Arb& x) {
  Arb ret; arb_cos(ret.ref(),x.cref(),gprec);
  return ret;
}
inline Arb tan(const Arb& x) {
  Arb y; arb_tan(y.ref(),x.cref(),gprec);
  return y;
}
inline Arb acos(const Arb& x) {
  Arb ret; arb_acos(ret.ref(),x.cref(),gprec);
  return ret;
}
inline Arb acosh(const Arb& x) {
  Arb ret; arb_acosh(ret.ref(),x.cref(),gprec);
  return ret;
}
inline Arb abs(const Arb& x) {
  Arb y;
  arb_abs(y.ref(),x.cref());
  return y;
}
//Special functions
inline Arb pow(const Arb& x, const Arb& p) {
  Arb y; arb_pow(y.ref(),x.cref(),p.cref(),gprec);
  return y;
}
inline Arb m1F1(const Arb& x, const Arb& y, const Arb &z) {
  Arb w; arb_hypgeom_1f1(w.ref(),x.cref(),y.cref(),z.cref(),0,gprec);
  return w;
}
inline Arb exp(const Arb& x) {
  Arb y; arb_exp(y.ref(),x.cref(),gprec);
  return y;
}
inline Arb Gamma(const Arb& x) {
  Arb y; arb_gamma(y.ref(),x.cref(),gprec);
  return y;
}
inline Arb hypot(const Arb& x, const Arb& y) {
    Arb abs_x = abs(x);
    Arb abs_y = abs(y);
    if (abs_x < abs_y) std::swap(abs_x, abs_y);
    if (abs_x == zero) return zero;
    Arb r = abs_y / abs_x;
    return abs_x * sqrt(one + r*r);
}

//Utilities
inline std::ostream& operator<<(std::ostream& os, const Arb& a) {
  return (os<<a.str());
};

//////// Complex acb
class Acb {
  private:
    acb_t x;
  public:
    //constructors
    Acb() {acb_init(x);}
    Acb(double d1, double d2) {
      acb_init(x);
      acb_set_d_d(x,d1,d2);
    }
    Acb(int i1,int i2) {
      acb_init(x);
      acb_set_si_si(x,i1,i2);
    }
    Acb(Int i1,Int i2) {
      acb_init(x);
      acb_set_fmpz_fmpz(x,i1.cref(),i2.cref());
    }
    Acb(Arb x1, Arb x2) {
      acb_init(x);
      acb_set_arb_arb(x,x1.cref(),x2.cref());
    }
    Acb(std::string s1, std::string s2) {
      acb_init(x);
      Arb a(s1); Arb b(s2);
      acb_set_arb_arb(x,a.cref(),b.cref());
    }
    //copy constructors
    Acb(const Acb& other) {
      acb_init(x); acb_set(x,other.x);
    }
    //move constructor
    Acb(Acb&& other) {
      acb_init(x); acb_swap(x,other.x);
    }
    //destructor
    ~Acb() {acb_clear(x);}

    //assignment operator
    //copy assignment
    Acb& operator=(const Acb& other) {
      if(this!=&other) {
        acb_set(x,other.x);
      }
      return *this;
    }
    //Move assignment
    Acb& operator=(Acb&& other) noexcept {
      if(this!=&other) {
        acb_swap(x,other.x);
      }
      return *this;
    }
    //Accessor
    acb_t& ref() {return x;}
    const acb_t& cref() const {return x;}

    //Utility functions
    void set(double d) noexcept { acb_set_d(x,d);}
    void set(const std::string & s1, const std::string &s2, long prec=gprec) {
      acb_set_arb_arb(x,Arb(s1).cref(),Arb(s2).cref());
    }

    //print to stdout
    void print() const { acb_print(x); std::cout<<std::endl;}
    void show(long prec=gprec) const {acb_printn(x,gprec,0); std::cout<<std::endl;}

    //Give real and imaginary and errors
    Arb Re() const {
      Arb z;
      acb_get_real(z.ref(),x);
      return z;
    };
    Arb Im() const {
      Arb z;
      acb_get_imag(z.ref(),x);
      return z;
    };
    Acb err() {
      Arb y; Arb z;
      arb_get_rad_arb(y.ref(),this->Re().cref());
      arb_get_rad_arb(z.ref(),this->Im().cref());
      return Acb(y,z);
    };
    Acb rel_err() {
      Arb y; Arb z; Arb yb; Arb zb;
      arb_get_rad_arb(y.ref(),this->Re().cref());
      arb_get_mid_arb(yb.ref(),this->Re().cref());
      arb_get_rad_arb(z.ref(),this->Im().cref());
      arb_get_mid_arb(zb.ref(),this->Im().cref());
      Arb baseq=sqrt(yb*yb+zb*zb);
      return Acb((y)/baseq,z/baseq);
    };
    //Arithmetic overloads
    Acb operator+(const Acb& rhs) const {
      Acb result;
      acb_add(result.x,x,rhs.x,gprec);
      return result;
    };
    Acb operator+(const int b) const {
      return (*this)+Acb(b,0);
    };
    Acb operator+(const Int b) const {
      return (*this)+Acb(b,Int(0));
    };
    Acb operator+(const double b) const {
      return (*this)+Acb(b,0.0);
    };
    Acb operator-(const Acb& rhs) const {
      Acb result;
      acb_sub(result.x,x,rhs.x,gprec);
      return result;
    };
    Acb operator-(const int b) const {
      return (*this)-Acb(b,0);
    };
    Acb operator-(const Int b) const {
      return (*this)-Acb(b,Int(0));
    };
    Acb operator-(const double b) const {
      return (*this)-Acb(b,0.0);
    };
    Acb operator-() {
      Acb result;
      acb_neg(result.x,x);
      return result;
    };

    Acb operator*(const Acb& rhs) const {
      Acb result;
      acb_mul(result.x,x,rhs.x,gprec);
      return result;
    }
    Acb operator*(const int b) const {
      return (*this)*Acb(b,0);
    };
    Acb operator*(const Int b) const {
      return (*this)*Acb(b,Int(0));
    };
    Acb operator*(const double b) const {
      return (*this)*Acb(b,0.0);
    };

    Acb operator/(const Acb& rhs) const {
      Acb result;
      acb_div(result.x,x,rhs.x,gprec);
      return result;
    }
    Acb operator/(const int b) const {
      return (*this)/Acb(b,0);
    };
    Acb operator/(const Int b) const {
      return (*this)/Acb(b,Int(0));
    };
    Acb operator/(const double b) const {
      return (*this)/Acb(b,0.0);
    };
    //Inequalities
    bool operator==(const Acb& rhs) const {
      return acb_overlaps(this->cref(),rhs.cref());
      };

};
//Non-member arithmetic overloads
inline Acb operator+(int a, Acb rhs) {
  return rhs+a;
}
inline Acb operator+(Int a, Acb rhs) {
  return rhs+a;
}
inline Acb operator*(int a, Acb rhs) {
  return rhs*a;
}
inline Acb operator*(Int a, Acb rhs) {
  return rhs*a;
}
inline Acb operator/(int a, Acb rhs) {
  return (Acb(1,0)/Acb(rhs))*a;
}
inline Acb operator/(Int a, Acb rhs) {
  return (Acb(1,0)/Acb(rhs))*a;
}

//Important complex numbers
inline Acb c0(0,0);
inline Acb c1(1,0);
inline Acb c2(2,0);
inline Acb c3(3,0);
inline Acb ci(0,1);
inline Acb cpi() {
  Arb x(0);
  arb_const_pi(x.ref(),gprec);
  return Acb(x,zero);
}
inline Acb cnan() {
  Acb x(c0); acb_indeterminate(x.ref());
  return x;
}

//Some functions
inline Arb abs(const Acb& x) {
  Arb y; acb_abs(y.ref(),x.cref(),gprec);
  return y;
}

//Trignometric functions
inline Acb sin(const Acb& x) {
  Acb y; acb_sin(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb cos(const Acb& x) {
  Acb y; acb_cos(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb tan(const Acb& x) {
  Acb y; acb_tan(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb acos(const Acb& x) {
  Acb y; acb_acos(y.ref(),x.cref(),gprec);
  return y;
}

//Special functions
inline Acb Gamma(const Acb& x) {
  Acb y; acb_gamma(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb Pochammer(const Acb& x,int n) {
  return Gamma(x+n)/Gamma(x);
}
inline Acb log(const Acb& x) {
  Acb y; acb_log(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb exp(const Acb& x) {
  Acb y; acb_exp(y.ref(),x.cref(),gprec);
  return y;
}
inline Acb pow(const Acb& x, const Acb& p) {
  Acb y; acb_pow(y.ref(),x.cref(),p.cref(),gprec);
  return y;
}

////Useful misc. functions
inline unsigned int roof(unsigned int n) {
  return (n+1)>>1;
}
inline bool isnan(const Acb& x) {
  arf_t y; arf_init(y); arf_t z; arf_init(z);
  arf_set(y,arb_midref(x.Re().cref()));
  arf_set(z,arb_midref(x.Im().cref()));
  bool ret=arf_is_nan(y)||arf_is_nan(z);
  arf_clear(y); arf_clear(z);
  return ret;
}
inline Acb cpow(Acb & a, int e) {
  if(e<0) std::cerr<<"Negative exponent"<<std::endl;
  Acb res=c1;
  for(int i=1;i<=e;++i) {
    res= res*a;
  }
  return res;
}

//Utilities
inline std::ostream& operator<<(std::ostream& os, const Acb& a) {
  return (os<<a.Re().str()<<"+I*"<<a.Im().str());
};

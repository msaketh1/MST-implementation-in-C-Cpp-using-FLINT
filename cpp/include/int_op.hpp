#pragma once
#include <iostream>
#include <functional>
#include <cmath>
#include <flint/fmpz.h>
#include <stdexcept>
#include <string>
#include <vector>

//Essentials
inline bool is_odd(int n) {
  return (n%2==1);
}
inline bool is_even(int n) {
  return !is_odd(n);
}
inline int mpow(int n) {
  if(n%2) return -1; else return 1;
};
inline size_t num_digits(int l) {
  int count=0;
  while(l) {
    count++;
    l/=10;
  }
  return count;
}
const int base=10;
//Selections
inline size_t fact(size_t n) {
  if(n<0) {
    std::cerr<<"invalid"<<std::endl;
    return 0;
  }
  size_t p1=1;
  for(size_t i=1;i<=n;i++) {
    p1*=i;
  }
  return p1;
}

inline size_t nPr(const size_t n,const size_t r) {
  if(r>n) {
    std::cerr<<"invalid"<<std::endl; return 0;
  }
  if(n==0) return 1;
  size_t p1=n;
  for(size_t i=1;i<n-r;i++) {
    p1*=(n-i);
  }
  return p1;
}

inline void fact_vec(std::vector<size_t>& fill) {
  if(!fill.size()) {return;}
  size_t size=fill.size(); fill[0]=1;
  for(size_t i=0;i<size;i++) {
    fill[i]=fill[i-1]*(i+1);
  }
}

inline void nPr_vec(std::vector<size_t>& fill, int n0=0) {
  if(!fill.size()) {return;}
  size_t size=fill.size(); fill[0]=nPr(size,n0);
  for(size_t i=0;i<size;i++) {
    fill[i]=fill[i-1]*(size-i-n0-1);
  }
}

// Arbitrary-precision integers: a C++ wrapper for fmpz_t

class Int {
  private:
    fmpz_t x;
  public:
    //constructors
    Int() {fmpz_init(x);}
    Int(int n) {
      fmpz_init(x);
      fmpz_set_si(x,n);
    }
    Int(size_t n) {
      fmpz_init(x);
      fmpz_set_ui(x,n);
    }
    Int(const std::string& s) {
      fmpz_init(x);
      if(fmpz_set_str(x,s.c_str(),10)!=0) {
        fmpz_clear(x);
        throw std::runtime_error("invalid string for fmpz_t");
      }
    }

    //copy constructors
    Int(const Int& other) {
      fmpz_init(x); fmpz_set(x,other.x);
    }
    //move constructor
    Int(Int&& other) {
      fmpz_init(x); fmpz_swap(x,other.x);
    }
    //Destructor
    ~Int() {fmpz_clear(x);}

    //Assignment operator
    //Copy assignment
    Int& operator=(const Int& other) {
      if(this!=&other) {
        fmpz_set(x,other.x);
      }
      return *this;
    }
    //Move assignment
    Int& operator=(Int&& other) noexcept {
      if(this!=&other) {
        fmpz_swap(x,other.x);
      }
      return *this;
    }
    //Accessor
    fmpz_t& ref() {return x;}
    const fmpz_t& cref() const {return x;}

    //Utility functions
    void set(int n) noexcept { fmpz_set_si(x,n);}
    void set(size_t n) noexcept { fmpz_set_ui(x,n);}
    void set(const std::string & s, int base=10) {
      if(fmpz_set_str(x,s.c_str(),base)!=0) {
        throw std::runtime_error("Invalid string for fmpz_t");
      }
    }
    //print to stdout
    void show() const { fmpz_print(x); std::cout<<std::endl;}

    //Convert to string
    std::string str(int based=base) const {
      char* buf=fmpz_get_str(NULL,based,x);
      std::string s(buf);
      flint_free(buf);
      return s;
    }

    //Arithmetic overloads
    Int operator+(const Int& rhs) const {
      Int result;
      fmpz_add(result.x,x,rhs.x);
      return result;
    };
    Int operator+(const int b) const {
      return (*this)+Int(b);
    };
    Int operator-(const Int& rhs) const {
      Int result;
      fmpz_sub(result.x,x,rhs.x);
      return result;
    };
    Int operator-(const int b) const {
      return (*this)-Int(b);
    };
    const Int operator-() const {
      Int result;
      fmpz_neg(result.x,x);
      return result;
    };

    Int operator*(const Int& rhs) const {
      Int result;
      fmpz_mul(result.x,x,rhs.x);
      return result;
    }
    Int operator*(const int b) const {
      return (*this)*Int(b);
    };

    Int operator/(const Int& rhs) const {
      Int result;
      fmpz_divexact(result.x,x,rhs.x);
      return result;
    }
    Int operator/(const int b) const {
      return (*this)/Int(b);
    };
    //Accumulations
    Int& operator+=(const Int& rhs) {
        fmpz_add(x, x, rhs.x);
        return *this;
    }
    Int& operator-=(const Int& rhs) {
        fmpz_sub(x, x, rhs.x);
        return *this;
    }
    Int& operator*=(const Int& rhs) {
        fmpz_mul(x, x, rhs.x);
        return *this;
    }
    Int& operator/=(const Int& rhs) {
        fmpz_divexact(x, x, rhs.x);
        return *this;
    }
    //Inequalities
    bool operator==(const Int& rhs) const {
      return fmpz_equal(x,rhs.cref());
    }
    bool operator!=(const Int& rhs) const {
      return !(fmpz_equal(x,rhs.cref()));
    }
    bool operator==(const int& rhs) const {
      return fmpz_equal(x,Int(rhs).cref());
    }
    bool operator!=(const int& rhs) const {
      return !(fmpz_equal(x,Int(rhs).cref()));
    }
};

//Functions
inline Int fact(Int& n) {
  Int ret;
  fmpz_fac_ui(ret.ref(),fmpz_get_ui(n.cref()));
  return ret;
}
inline Int Ifact(size_t n) {
  Int ret;
  fmpz_fac_ui(ret.ref(),n);
  return ret;
}
inline Int InCr(size_t n,size_t r) {
  Int ret;
  fmpz_bin_uiui(ret.ref(),n,r);
  return ret;
}

inline std::ostream& operator<<(std::ostream& os, const Int& a) {
  return (os<<a.str());
};

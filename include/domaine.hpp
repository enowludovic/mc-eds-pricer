#ifndef DOMAINE_HPP
#define DOMAINE_HPP

//Bibliothéques


//Contenu
template<class K>
class Intervalle;

template<class Domain>
class Complementaire;

template<class K>
class Intervalle{

	private:
		K l_;
		K r_;

	public:
		Intervalle(const K l, const K r) : l_(l), r_(r) {};
		bool contains(const K &x) const {return l_ <= x && x <= r_;};
		K left() const{return l_;};
		K right() const{return r_;};
};

template <class Domain>
class Complementaire {
    private:
        Domain D_;
    public:
        Complementaire(const Domain & D) :  D_(D) {};

        template <class T>
        bool contains(const T & x) const {return 1 - D_.contains(x);};
};

#endif
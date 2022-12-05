#!/usr/bin/env python
import unittest
import logging
import sys
import timeit

import random
from random import sample
from tri import *

class TestTri(unittest.TestCase):
    """
    Classe de test permettant de valider le bon fonctionnement des fonctions de tri
    """

    def setUp(self):
        """
        Initialisation d'un tableau random de taille n pour le dernier cas de test
        Comparaison possible avec le tableau trié gràce à la fonction sort
        """

        n=100
        tableau_n = random.sample(range(1,n+1), n)
        tableau_n_sorted = tableau_n
        sorted(tableau_n_sorted)

        self.tableau=[[1,2,2],tableau_n]
        print ("test");
        self.longueur=[3,n]
        self.tableau_res=[[1,2,2],tableau_n_sorted]

        p=1
        tableau_1 = random.sample(range(1,p+1), p)
        tableau_1_sorted = tableau_1
        sorted(tableau_1_sorted)

        self.tableau1=[[1,2,2],tableau_1]
        self.longueur1=[3,p]
        self.tableau_res1=[[1,2,2],tableau_1_sorted]

    def test_tri_selection(self):
        print("tri_selection")
        start = timeit.default_timer()
        for i in range(len(self.longueur)):
            self.assertEqual(tri_selection(self.tableau[i],self.longueur[i]),self.tableau_res[i])
            self.assertEqual(tri_selection(self.tableau1[i],self.longueur1[i]),self.tableau_res1[i])
        end = timeit.default_timer()
        print("runtime = ")
        print(end - start)


    def test_tri_recursif(self):
        print("tri_recursif")
        for i in range(len(self.longueur)):
            self.assertEqual(tri_recursif(self.tableau[i],self.longueur[i]),self.tableau_res[i])

    def test_tri_insertion(self):
        print("tri_insertion")
        for i in range(len(self.longueur)):
            self.assertEqual(tri_insertion(self.tableau[i],self.longueur[i]),self.tableau_res[i])
            self.assertEqual(tri_insertion(self.tableau1[i],self.longueur1[i]),self.tableau_res1[i])

    def test_tri_fusion(self):
        print("tri_fusion")
        for i in range(len(self.longueur)):
            self.assertEqual(tri_fusion(self.tableau[i],self.longueur[i]),self.tableau_res[i])

    def test_tri_bulle(self):
        print("tri_bulle")
        for i in range(len(self.longueur)):
            self.assertEqual(tri_bulle(self.tableau[i],self.longueur[i]),self.tableau_res[i])
            self.assertEqual(tri_bulle(self.tableau1[i],self.longueur1[i]),self.tableau_res1[i])

    def test_tri_rapide(self):
        print("tri_bulle")
        for i in range(len(self.longueur)):
            self.assertEqual(tri_rapide(self.tableau[i],self.longueur[i]),self.tableau_res[i])
            self.assertEqual(tri_rapide(self.tableau1[i],self.longueur1[i]),self.tableau_res1[i])

if __name__ == '__main__':
    unittest.main()

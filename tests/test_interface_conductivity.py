"""Tests de la conductividad en las interfaces (Actividad 1, paso 3a)"""
import numpy as np
import pytest

from minipde.operators import interface_conductivity


@pytest.mark.parametrize("mean", ["harmonic", "arithmetic"])
def test_constant_k_is_preserved(mean):
    # Con k constante, cualquier media debe devolver esa misma constante.
    k = np.full(6, 2.5)
    k_half = interface_conductivity(k, mean=mean)
    assert k_half.shape == (5,)
    np.testing.assert_allclose(k_half, 2.5, rtol=0, atol=1e-15)


def test_known_values():
    # k_i = 1, k_{i+1} = 3: armónica = 2*1*3/4 = 1.5, aritmética = 2.
    k = np.array([1.0, 3.0])
    np.testing.assert_allclose(interface_conductivity(k, "harmonic"), [1.5])
    np.testing.assert_allclose(interface_conductivity(k, "arithmetic"), [2.0])


def test_harmonic_not_greater_than_arithmetic():
    # Desigualdad entre medias: armónica <= aritmética (resistencias en serie).
    k = np.array([200.0, 120.0, 50.0, 80.0, 1.0])
    assert np.all(interface_conductivity(k, "harmonic") <= interface_conductivity(k, "arithmetic"))


@pytest.mark.parametrize(
    "k, mean",
    [
        ([1.0, 0.0, 2.0], "harmonic"),       # k no estrictamente positiva
        ([1.0, -1.0], "harmonic"),
        ([1.0, np.nan], "harmonic"),         # k no finita
        ([1.0], "harmonic"),                 # menos de 2 nodos
        ([1.0, 2.0], "geometric"),           # media desconocida
    ],
)
def test_invalid_input_raises(k, mean):
    with pytest.raises(ValueError):
        interface_conductivity(k, mean=mean)

// TEMP #1175 - crashes on purpose if the address has ?crash; read once, as the address may change.
const crashWanted = new URLSearchParams(window.location.search).has('crash');

export const CrashTest = () => {
  if (crashWanted) {
    throw new Error('Emulated crash');
  }
  return null;
};

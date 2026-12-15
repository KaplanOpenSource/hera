import { create } from 'zustand';

// A request to show one document in its tab; the counter makes a repeat request fresh.
export type ShowDocumentRequest = {
  docOid: string,
  seq: number,
};

type ShowDocumentStore = {
  request: ShowDocumentRequest | null,
  showDocument: (docOid: string) => void,
};

// Lets any component ask the project layout to open a document tab.
export const useShowDocumentStore = create<ShowDocumentStore>((set) => {
  return {
    request: null,
    showDocument: (docOid) => {
      return set((state) => {
        return { request: { docOid, seq: (state.request?.seq ?? 0) + 1 } };
      });
    },
  };
});
